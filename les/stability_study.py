"""Short-wave stability checks for both D3Q19 collision options.

The periodic shear test removes all boundary and wall effects. The empty duct
then exercises the velocity command at physical airfoil gust scales. A 3-D
Fourier scan checks additional propagation directions without fitting to a run.
"""
import argparse
import csv
import itertools
import math
from pathlib import Path

import numpy as np

from astra_les import Flow


MODELS = ("regularized", "recursive")


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def shear_matrix(k, speed, tau, collision):
    """Exact amplification of the transverse momentum and xz moment.

    The lattice velocities group into three x speeds. Their z momenta have
    moments m, h and b*m + d*h of orders 0, 1 and 2 in the x speed.
    """
    b, d = 1./3., 0.
    if collision=="recursive":
        b, d = b-speed**2, 2.*speed
    keep = 1.-1./tau
    p, s = np.cos(k), -1j*np.sin(k)
    m, h = 1.+b*(p-1.), s+d*(p-1.)
    return np.stack([m, h, keep*s*b+speed*m/tau, keep*(p+s*d)+speed*h/tau],
                    axis=-1).reshape(-1, 2, 2)


def mode_measurement(collision, order=36):
    """Measure one eigenvalue after the fast initial component decays."""
    n, speed, tau = 96, .06, .500072
    k = 2.*math.pi*order/n
    matrix = shear_matrix(k, speed, tau, collision)[0]
    values = np.linalg.eigvals(matrix)
    target = values[np.argmax(abs(values))]
    with Flow((n, 1, 4), 1., 1., 1., (tau-.5)/3., velocity=(speed, 0., 0.),
              boundary="periodic", cs=0., collision=collision) as flow:
        u = np.zeros(flow.shape+(3,))
        u[..., 0] = speed
        u[..., 2] = 1.e-6*np.cos(k*np.arange(n))[:, None, None]
        flow.initialize(u)
        history = []
        for step in range(1, 241):
            flow.trial()
            flow.commit()
            if step>=80:
                signal = flow.fields()["velocity"][:, 0, 0, 2]
                history.append(np.fft.fft(signal)[order])
    r = np.asarray(history)
    fit = np.vdot(r[:-1], r[1:])/np.vdot(r[:-1], r[:-1])
    return dict(collision=collision, order=order, sites=n, speed=speed, tau=tau,
                predicted_gain=abs(target), measured_gain=abs(fit),
                predicted_cycles_per_step=-np.angle(target)/(2.*np.pi),
                measured_cycles_per_step=-np.angle(fit)/(2.*np.pi),
                absolute_complex_error=abs(fit-target))


def empty_duct(cells, collision, sgs=.16, planes=1):
    """Convect a sinusoidal vertical gust with no body anywhere in the domain."""
    speed, chord, mach_scale, freq = 7.5, .08, .06, 37.5
    dx = chord/cells
    dt = mach_scale*dx/speed
    steps = 500*cells
    history = np.empty((steps, 2))
    probe = np.array([[cells, 0, 0]])
    with Flow((6*cells+1, planes, 4), dx, dt, 1.2, 1.5e-5, velocity=(speed, 0., 0.),
              boundary="radiation", ramp_steps=50*cells, gust_amplitude=.3,
              gust_frequency=freq, cs=sgs, collision=collision) as flow:
        for k in range(steps):
            flow.trial()
            flow.commit()
            f = flow.probes(probe)
            history[k] = f["velocity"][0, 2], f["pressure"][0]
        profile = flow.fields()["velocity"][:, 0, 0, 2]
    # Fit the requested harmonic and an intercept over the final six complete
    # periods. Measure all residual frequencies, including any unexpected peak.
    t = np.arange(1, steps+1)*dt
    use = slice(steps//2, None)
    angle = 2.*np.pi*freq*t[use]
    basis = np.column_stack((np.sin(angle), np.cos(angle), np.ones(len(angle))))
    u = history[use, 0]
    coef = np.linalg.lstsq(basis, u, rcond=None)[0]
    residual = u-basis@coef
    window = np.hanning(len(u))
    spectrum = 2.*abs(np.fft.rfft(window*residual))/window.sum()
    frequencies = np.fft.rfftfreq(len(u), dt)
    peak = 1+int(np.argmax(spectrum[1:]))
    row = dict(collision=collision, cells=cells, planes=planes, cs=sgs, dt=dt,
               steps=steps, tau=.5+3.*1.5e-5*dt/dx**2,
               amplitude_m_s=np.linalg.norm(coef[:2]),
               phase_deg=np.degrees(np.arctan2(coef[1], coef[0])),
               pressure_std_pa=np.std(history[use, 1]),
               rms_residual_m_s=np.sqrt(np.mean(residual**2)),
               residual_peak_hz=frequencies[peak], peak_amplitude_m_s=spectrum[peak])
    return row, t, history[:, 0], profile


# An independent reduced 3-D symbol uses density, momenta and five independent
# deviatoric second moments. These determine every post-collision population.
E = np.array([e for e in itertools.product((-1, 0, 1), repeat=3) if sum(map(abs, e))<3])
X, Y, Z = E.T
WEIGHTS = np.array([1./3., 1./18., 1./36.])[abs(E).sum(axis=1)]
REDUCE = np.array([np.ones(19), X, Y, Z, X*X-Z*Z, Y*Y-Z*Z, X*Y, X*Z, Y*Z])


def reconstruct(m, tau, collision):
    """Smooth moment map for complex-step differentiation about a uniform flow."""
    rho, u = m[0], m[1:4]/m[0]
    xx, yy, xy, xz, yz = m[4:]
    second = rho*np.outer(u, u)
    p = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, 0.]])-second
    p = (1.-1./tau)*(p-np.eye(3)*np.trace(p)/3.)
    quadratic = np.einsum("ki,kj,ij->k", E, E, second+p)
    f = WEIGHTS*(rho+3.*rho*(E@u)+4.5*quadratic-1.5*np.trace(second))
    if collision=="recursive":
        for i, j in itertools.permutations(range(3), 2):
            moment = rho*u[i]*u[j]**2+u[i]*p[j, j]+2.*u[j]*p[i, j]
            f += .25*E[:, i]*(E[:, j]**2-2*(abs(E).sum(axis=1)==1))*moment
    return f


def jacobian(velocity, tau, collision):
    """Differentiate the post-collision reconstruction at unit density."""
    x, y, z = velocity
    base = np.array([1., x, y, z, x*x-z*z, y*y-z*z, x*y, x*z, y*z])
    # SGS has zero linear contribution here. Its stress increment is O(P²)
    # near the equilibrium P=0. Tau in this calculation is the molecular one.
    return np.stack([np.imag(reconstruct(base+1.e-26j*d, tau, collision))*1.e26
                     for d in np.eye(9)], axis=1)


def scan(velocity, tau, collision, vectors):
    matrix = jacobian(velocity, tau, collision)
    unstable = 0
    maximum = -np.inf
    for j in range(0, len(vectors), 2048):
        batch = vectors[j:j+2048]
        phase = np.exp(-1j*(batch@E.T))
        symbols = np.einsum("ie,ke,ej->kij", REDUCE, phase, matrix, optimize=True)
        gain = abs(np.linalg.eigvals(symbols)).max(axis=1)
        unstable += np.count_nonzero(gain>1.+1.e-9)
        if gain.max()>maximum:
            maximum = gain.max()
            location = batch[gain.argmax()]/(2.*np.pi)
    return dict(collision=collision, ux=velocity[0], uy=velocity[1], uz=velocity[2],
                tau=tau, waves=len(vectors), growing=unstable, peak_gain=maximum,
                kx=location[0], ky=location[1], kz=location[2])


def oblique_measurement(collision, case):
    """Excite two oblique short waves in a three-dimensional periodic lattice."""
    if case == "turned":
        velocity, shape, order = (.05, .03, .015), (4, 64, 64), (2, 1, 1)
        polarization = np.array([1., 0., 0.])
        end = 2048
    elif case == "axial":
        velocity, shape, order = (.1, 0., 0.), (64, 32, 32), (1, 15, 15)
        polarization = np.array([0., 1., -1.])/math.sqrt(2.)
        end = 960
    else:
        raise ValueError("oblique test requires turned or axial base flow")
    tau = .500072
    k = 2.*np.pi*np.array(order)/shape
    matrix = (REDUCE*np.exp(-1j*(E@k))) @ jacobian(velocity, tau, collision)
    values = np.linalg.eigvals(matrix)
    target = values[np.argmax(abs(values))]
    phase = np.einsum("i,ijkl->jkl", k, np.indices(shape))
    wave = np.cos(phase)[..., None]*polarization
    transform = np.exp(-1j*phase)
    mean = np.dot(velocity, polarization)
    with Flow(shape, 1., 1., 1., (tau-.5)/3., velocity=velocity,
              boundary="periodic", cs=0., collision=collision) as flow:
        flow.initialize(velocity+1.e-6*wave)
        # Fit the final 256 intervals after initial modal transients.
        signal = []
        for step in range(1, end+1):
            flow.trial()
            flow.commit()
            if step>=end-256:
                u = flow.fields()["velocity"]@polarization
                signal.append((transform*(u-mean)).sum())
    r = np.array(signal)
    fit = np.vdot(r[:-1], r[1:])/np.vdot(r[:-1], r[:-1])
    return dict(collision=collision, case=case, steps=end, tau=tau, predicted_gain=abs(target),
                measured_gain=abs(fit), predicted_cycles_per_step=-np.angle(target)/(2.*np.pi),
                measured_cycles_per_step=-np.angle(fit)/(2.*np.pi),
                absolute_complex_error=abs(fit-target))


def plot(directory):
    """Illustrate the gain, last gust period and final spatial profile."""
    from validation_report import INK, MUTED, ORANGE, TEAL, plt, save

    def read(name):
        return np.genfromtxt(directory/(name+".csv"), delimiter=",", names=True,
                             dtype=None, encoding="utf-8")

    gain, trace, profile = (read(k) for k in ("gain", "trace", "profile"))
    fig = plt.figure(figsize=(11., 5.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=(1., 1.22))
    spectral, history, final = (fig.add_subplot(g) for g in (grid[:, 0], grid[0, 1], grid[1, 1]))
    for model, color, label in [("regularized", ORANGE, "Second order"),
                                 ("recursive", TEAL, "Recursive")]:
        style = dict(color=color, lw=1.8, label=label)
        line = gain[(gain["collision"]==model) & (gain["tau"]==.500072)]
        if not len(line):
            continue
        spectral.plot(line["cycles_per_site"], 100.*(line["gain"]-1.), **style)
        line = trace[(trace["collision"]==model) & (trace["cells"]==16)]
        history.plot(1000.*line["time_s"], line["velocity_z_m_s"], **style)
        line = profile[(profile["collision"]==model) & (profile["cells"]==16)]
        final.plot(line["site"]/16., line["velocity_z_m_s"], marker=".", ms=4., **style)
    spectral.axhline(0., color=INK, ls="--", lw=.9, zorder=0)
    spectral.axhspan(0., 1., facecolor=ORANGE, alpha=.055, lw=0., zorder=0)
    spectral.text(.017, .68, "Growing modes", fontsize=9, color=MUTED)
    spectral.set(xlim=(0., .5), ylim=(-4.75, .95), xlabel="Spatial frequency (cycles per site)",
                 ylabel="Change in amplitude per step (%)")
    spectral.legend(loc="lower left")
    history.set(xlim=(288, 320), xlabel="Time (ms)", ylabel="Vertical speed (m/s)")
    final.set(xlim=(0., 2.), xlabel="Distance from inlet (chords)", ylabel="Vertical speed (m/s)")
    for ax, heading in ((spectral, "Periodic shear wave"), (history, "Probe one chord downstream"),
                        (final, "Empty duct at 320 ms")):
        ax.set_title(heading, loc="left")
        ax.grid(axis="y", color="#e3e8ed")
        ax.set_axisbelow(True)
    save(fig, directory/"stability.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--plot", action="store_true", help="render the SVG with Matplotlib")
    parser.add_argument("--collision", choices=(*MODELS, "both"), default="both",
                        help="compare both collision models by default")
    args = parser.parse_args()
    modes = MODELS if args.collision=="both" else (args.collision,)
    args.out.mkdir(parents=True, exist_ok=False)
    write(args.out/"periodic.csv", [mode_measurement(m, order)
                                    for m in modes for order in (16, 24, 32, 36, 42)])
    k = np.linspace(0., np.pi, 513)
    curves = []
    for model in modes:
        for speed, tau in ((.06, .500072), (.06, .50288), (.06, .50576), (.05, .524)):
            values = np.linalg.eigvals(shear_matrix(k, speed, tau, model))
            gain = abs(values).max(axis=1)
            curves.extend(dict(collision=model, speed=speed, tau=tau, cycles_per_site=a/(2.*math.pi),
                               gain=b) for a, b in zip(k, gain))
    write(args.out/"gain.csv", curves)
    rows, traces, profiles = [], [], []
    for model in modes:
        for cells in (16, 24):
            row, time, signal, profile = empty_duct(cells, model)
            rows.append(row)
            for t, value in zip(time[-50*cells:], signal[-50*cells:]):
                traces.append(dict(collision=model, cells=cells, time_s=t, velocity_z_m_s=value))
            profiles.extend(dict(collision=model, cells=cells, site=j, velocity_z_m_s=value)
                            for j, value in enumerate(profile))
    write(args.out/"gust.csv", rows)
    write(args.out/"trace.csv", traces)
    write(args.out/"profile.csv", profiles)
    a = np.linspace(0., np.pi, 33)
    grid = np.stack(np.meshgrid(a, a, a), axis=-1).reshape(-1, 3)
    random = np.random.default_rng(603).uniform(-np.pi, np.pi, (20000, 3))
    vectors = np.vstack((grid, random))
    # The final point uses cylinder.py's actual dt = 1/416 at 24 intervals per D.
    cases = [((.06, 0., 0.), .500072), ((.05, .03, .015), .500072), ((.1, 0., 0.), .500072),
             ((.06, 0., .0024), .500072), ((.06, 0., 0.), .500108), ((.06, 0., .0024), .500108),
             ((.06, 0., 0.), .50288), ((.06, 0., 0.), .50576), ((.05, 0., 0.), .524),
             ((24./416., 0., 0.), .5+.03*24.**2/416.)]
    write(args.out/"scan.csv", [scan(u, tau, m, vectors) for u, tau in cases for m in modes])
    write(args.out/"oblique.csv", [oblique_measurement(m, case) for case in ("turned", "axial")
                                  for m in modes])
    if args.plot:
        plot(args.out)
    print(f"Periodic shear and duct comparisons saved in {args.out}")


if __name__ == "__main__":
    main()
