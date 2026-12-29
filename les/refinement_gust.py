"""Nonperiodic high-Re stability controls with no wing or other forcing.

Compare the same fine and two-level lattices through the last six complete
periods. Use a fresh output root or new argument combination for each run.
"""
import argparse
from pathlib import Path
import time

import numpy as np

from astra_les import Flow
from refined_les import RefinedFlow
from refinement_study import hashes, write


U, CHORD, GUST, HZ = 7.5, .08, .30, 37.5
X = np.array([.5, 1.5, 2.5, 5.0])   # chord lengths downstream of inlet


def fit(t, v):
    omega_t = 2.*np.pi*HZ*t
    mat = np.column_stack((np.sin(omega_t), np.cos(omega_t), np.ones_like(t)))
    a = np.linalg.lstsq(mat, v, rcond=None)[0]
    residual = v-mat@a
    spectrum = 2.*abs(np.fft.rfft(residual, axis=0))/len(t)
    if len(t) % 2 == 0:
        spectrum[-1] *= .5  # The Nyquist line has no negative-frequency partner.
    freqs = np.fft.rfftfreq(len(t), t[1]-t[0])
    high = freqs >= 4.*HZ
    mode = np.argmax(spectrum[high], axis=0)
    return (a[0]+1j*a[1], np.sqrt(np.mean(residual**2, axis=0)),
            np.max(spectrum[high], axis=0), freqs[high][mode])


def compare(cells, corners, boundary, threads):
    if cells not in (16, 32, 64):
        raise ValueError("use 16, 32 or 64 intervals per chord")
    dx = CHORD/cells
    dt = dx*.06/U
    steps = 500*cells
    shape = (6*cells+1, 24, 24) if corners else (6*cells+1, 1, 8)
    lo = (3*cells//4, 4 if corners else 0, 4 if corners else 0)
    hi = (17*cells//4, 18 if corners else 0, 18 if corners else 7)
    sites = np.column_stack((np.rint(cells*X).astype(int), np.full(4, shape[1]//2),
                             np.full(4, shape[2]//2)))
    cfg = dict(shape=shape, dx=dx, dt=dt, rho=1.2, nu=1.5e-5, velocity=(U, 0., 0.),
               cs=.16, boundary=boundary, collision="recursive", threads=threads,
               ramp_steps=50*cells, gust_amplitude=GUST, gust_frequency=HZ)
    # Tiny deterministic transverse seeds retain a homogeneous span and
    # vertical direction for the thin-domain control, full 3-D otherwise.
    rng = np.random.default_rng(2814)
    u = np.zeros(shape+(3,))
    u[..., 1:] = rng.normal(0., 1.e-6, size=(shape if corners else (shape[0], 1, 1))+(2,))
    t = np.arange(1, steps+1)*dt
    last = slice(steps//2, None)
    info = dict(options=cfg, fine_box=(lo, hi), probes=sites.tolist(), steps=steps,
                periods=round(steps*dt*HZ), tail_start=steps//2+1)
    history = []
    for key, solver in [("uniform", Flow), ("refined", RefinedFlow)]:
        extra = dict(fine_box=(lo, hi)) if key == "refined" else {}
        with solver(**cfg, **extra) as flow:
            flow.initialize(u)
            trace = np.empty((steps, len(sites), 3))
            peak_y = 0.
            for i in range(steps):
                flow.trial()
                flow.commit()
                p = flow.probes(sites)
                trace[i, :, :2] = p["velocity"][:, 1:]
                trace[i, :, 2] = p["pressure"]
                if i >= steps//2:
                    peak_y = max(peak_y, np.max(abs(p["velocity"][:, 1])))
            info[key] = dict(peak_tail_y_m_s=peak_y)
            if extra:
                info[key]["final_bounds"] = flow.extrema()
                info[key]["final_interface"] = flow.interface_diagnostics()
            history.append(trace)
            print(key, steps, "steps", flush=True)
    a, b = history
    ua = fit(t[last], a[last, :, 1])
    ub = fit(t[last], b[last, :, 1])
    ideal = GUST*np.exp(-2j*np.pi*HZ*X*CHORD/U)
    rows = []
    for j, x in enumerate(X):
        row = dict(chords=float(x), amplitude_change=abs(ub[0][j]/ua[0][j])-1.,
                   phase_change_deg=np.angle(ub[0][j]/ua[0][j], deg=True),
                   pressure_rms_difference_Pa=np.mean((b[last, j, 2]-a[last, j, 2])**2)**.5)
        for key, spectra, trace in (("uniform", ua, a), ("refined", ub, b)):
            h, rms, peak, freq = (v[j] for v in spectra)
            row[key] = dict(amplitude_m_s=abs(h), phase_vs_advection_deg=np.angle(h/ideal[j], deg=True),
                            residual_rms_m_s=rms, high_peak_m_s=peak, high_frequency_Hz=freq,
                            pressure_std_Pa=np.std(trace[last, j, 2]))
        rows.append(row)
    info["response"] = rows
    return info


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cells", choices=(16, 32, 64), type=int, default=16)
    cli.add_argument("--boundary", choices=("open", "radiation"), default="radiation")
    cli.add_argument("--corners", action="store_true")
    cli.add_argument("--threads", type=int, default=1)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    name = f"gust-{args.boundary}-{args.cells}" + ("-3d" if args.corners else "")
    path = args.out/name
    path.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    identities = hashes()
    result = compare(args.cells, args.corners, args.boundary, args.threads)
    if hashes() != identities:
        raise RuntimeError("solver changed during validation")
    write(path/"summary.json", dict(case=name, seconds=time.perf_counter()-start,
                                    sha256=identities, results=result))


if __name__ == "__main__":
    main()
