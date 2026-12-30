"""Fixed circular cylinder, Re_D = 100, periodic span and transverse direction.

Coordinates, times and coefficients are based on D=1 m, U=1 m/s, rho=1 kg/m³.
One homogeneous span plane is sufficient for this two-dimensional wake. The
default run uses a smaller domain than the comparison in Aarnes et al. Table 1.
"""
import argparse
from dataclasses import asdict
import csv
import json
import math
from pathlib import Path
import time

import numpy as np

from astra_les import Flow


# Independent overset-grid computation in a 50D x 50D domain at Mach 0.1.
# https://arxiv.org/pdf/1806.06776#page=14, Table 1, "Present, overset grid."
REFERENCE = {"cd_mean": 1.347, "cl_rms": .234, "st": .166}


def initial_field(flow):
    """Smooth incident flow from a streamfunction, plus a small symmetry-breaking vortex.

    The seed is part of the initial condition only. There is no imposed frequency.
    """
    x = flow.origin[0] + np.arange(flow.shape[0])[:, None, None]*flow.dx
    z = flow.origin[2] + np.arange(flow.shape[2])[None, None, :]*flow.dx
    r = np.hypot(x, z)
    # ψ = z (1 - exp(-max(2r-1,0)²)) + 0.02 exp(-2((x-1.4)²+z²)).
    d = np.maximum(2*r - 1., 0.)
    factor = np.exp(-d*d)
    slope = 4*d*factor/np.maximum(r, .5)
    seed = .02*np.exp(-2*((x-1.4)**2+z**2))
    u = np.zeros(flow.shape+(3,))
    u[..., 0] = 1. - factor + z*z*slope - 4*z*seed
    u[..., 2] = -z*x*slope + 4*(x-1.4)*seed
    return u


def skin(dx, span):
    count = int(math.ceil(math.pi/dx))
    angle = np.arange(count)*(2*math.pi/count)
    circle = .5*np.column_stack((np.cos(angle), np.zeros(count), np.sin(angle)))
    points = np.vstack([circle + (0., j*dx, 0.) for j in range(span)])
    return points, np.zeros_like(points), np.full(len(points), math.pi*dx/count)


def end_planes(shape):
    """Zero-based probe indices for both complete open planes, inlet first."""
    sites = np.indices((2, shape[1], shape[2])).reshape(3, -1).T
    sites[:, 0] *= shape[0]-1
    return sites


def boundary_reading(flow, sites):
    f = flow.probes(sites)
    ux = f["velocity"][:, 0].reshape(2, -1)
    rho = f["density"].reshape(2, -1)
    flux = np.sum(ux*rho, axis=1)*flow.dx**2
    return dict(time=flow.time, inlet_kg_s=float(flux[0]), outlet_kg_s=float(flux[1]),
                min_outlet_velocity_m_s=float(ux[1].min()))


def spectrum_peak(t, lift):
    """Independent check using the strongest non-DC peak, without a target frequency band."""
    size = 1 << (8*len(t)-1).bit_length()
    spectrum = np.abs(np.fft.rfft(np.hanning(len(t))*(lift-lift.mean()), n=size))
    k = int(np.argmax(spectrum[1:]))+1
    return k/(size*(t[1]-t[0]))


def analyze(t, drag, lift):
    # Use consecutive upwards CL=0 crossings to delimit complete periods.
    idx = np.flatnonzero((lift[:-1] <= 0.) & (lift[1:] > 0.))
    crossings = t[idx] - lift[idx]*(t[idx+1]-t[idx])/(lift[idx+1]-lift[idx])
    count = max(0, len(crossings)-1)
    results = dict(complete_cycles=count, settled=False)
    if count < 2 or np.ptp(lift)<1.e-5:
        return results
    durations = np.diff(crossings)
    st = count/(crossings[-1]-crossings[0])
    phase = (t >= crossings[0]) & (t < crossings[-1])
    cd, cl = drag[phase], lift[phase]
    st_fft = spectrum_peak(t, lift)
    rms = lambda a: float(np.sqrt(np.mean(a*a)))
    half = len(cl)//2
    change = abs(rms(cl[:half])-rms(cl[half:]))/rms(cl)
    period_cv = np.std(durations)/np.mean(durations)
    measured = dict(cd_mean=float(cd.mean()), cl_rms=rms(cl), st=float(st))
    results.update(measured)
    results.update(first_crossing=float(crossings[0]), last_crossing=float(crossings[-1]),
                   cl_mean=float(cl.mean()), st_fft=float(st_fft), period_cv=float(period_cv),
                   cl_rms_half_change=float(change),
                   relative_differences={k: measured[k]/v-1. for k, v in REFERENCE.items()},
                   settled=bool(count>=5 and period_cv<.05 and change<.05 and abs(st_fft/st-1)<.05))
    return results


def run(args):
    dx = 1./args.cells
    steps_per_time = math.ceil(math.sqrt(3)/(args.mach*dx))
    dt = 1./steps_per_time
    shape = ((args.upstream+args.downstream)*args.cells+1, args.span, args.height*args.cells)
    stop_step = round(args.end*steps_per_time)
    config = dict(shape=shape, dx=dx, dt=dt, rho=1., nu=.01, velocity=(1., 0., 0.),
                  origin=(-float(args.upstream), 0., -.5*args.height), boundary="open", cs=0.,
                  threads=args.threads, ib_iterations=args.ib_iterations, collision=args.collision)
    result = dict(config=config, steps=stop_step, grid_bytes=Flow.grid_bytes(shape),
                  blockage=1./args.height, mach=math.sqrt(3.)*dt/dx, average_after=args.average_after,
                  reference_overset_grid=REFERENCE)
    if args.estimate:
        print(json.dumps(result, indent=2))
        return
    args.out.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    scale = .5*args.span*dx  # dynamic pressure times area, D times actual periodic span
    surface = skin(dx, args.span)
    planes = end_planes(shape)
    boundary_history = []
    history = args.out/"history.csv"
    with Flow(**config) as flow, history.open("w", newline="") as dest:
        result["config"] = asdict(flow.config)
        result["markers"] = len(surface[0])
        flow.initialize(initial_field(flow))
        writer = csv.writer(dest, lineterminator="\n")
        writer.writerow(["step", "time", "cd", "cl", "slip_rms", "slip_max"])
        for step in range(1, stop_step+1):
            flow.trial(*surface)
            flow.commit()
            d = flow.diagnostics()
            cd, cl = d["force"][0]/scale, d["force"][2]/scale
            writer.writerow([step, flow.time, cd, cl, d["slip_rms"], d["slip_max"]])
            if step % max(1, steps_per_time//4) == 0 or step == stop_step:
                boundary_history.append(boundary_reading(flow, planes))
            if step % (5*steps_per_time) == 0 or step == stop_step:
                dest.flush()
                print(f"step {step}/{stop_step} t={flow.time:.3f} Cd={cd:.6f} Cl={cl:.6f} "
                      f"elapsed={time.monotonic()-started:.2f} s", flush=True)
        f = flow.fields()
        speed = np.linalg.norm(f["velocity"], axis=-1)
        result.update(peak_end_mach=float(speed.max()*math.sqrt(3.)*dt/dx),
                      end_density_range=[float(f["density"].min()), float(f["density"].max())])
        # Compact final section, including the fictitious interior. y is homogeneous.
        np.savez_compressed(args.out/"section.npz", velocity=f["velocity"][:, 0],
                            pressure=f["pressure"][:, 0])
    with (args.out/"boundaries.csv").open("w", newline="") as dest:
        writer = csv.DictWriter(dest, list(boundary_history[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(boundary_history)
    t, cd, cl, slip_rms, slip_max = np.loadtxt(history, skiprows=1, delimiter=",",
                                               usecols=(1, 2, 3, 4, 5), unpack=True, ndmin=2)
    window = t>=args.average_after
    if window.any():
        # Plane-centred continuum fluxes. Storage and lattice streaming mean
        # their difference alone is not a discrete mass residual.
        samples = [row for row in boundary_history if row["time"]>=args.average_after]
        imbalance = [row["inlet_kg_s"]-row["outlet_kg_s"] for row in samples]
        scale_mdot = args.height*args.span*dx
        result.update(wake=analyze(t[window], cd[window], cl[window]),
                      mean_flux_difference=float(np.mean(imbalance)/scale_mdot),
                      min_outlet_velocity_m_s=min(row["min_outlet_velocity_m_s"] for row in samples),
                      mean_slip_rms=float(slip_rms[window].mean()), worst_slip=float(slip_max[window].max()))
    result["elapsed_s"] = time.monotonic()-started
    text = json.dumps(result, indent=2, allow_nan=False)
    (args.out/"summary.json").write_text(text+"\n")
    print(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=16, help="grid intervals per diameter")
    parser.add_argument("--span", type=int, default=1, help="homogeneous y planes")
    parser.add_argument("--upstream", type=int, default=8, help="diameters before centre")
    parser.add_argument("--downstream", type=int, default=16, help="diameters after centre")
    parser.add_argument("--height", type=int, default=16, help="transverse period in diameters")
    parser.add_argument("--mach", type=float, default=.1, help="upper bound for inlet Mach")
    parser.add_argument("--end", type=float, default=110., help="convective times")
    parser.add_argument("--average-after", type=float, default=60., help="discard startup before this time")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--collision", choices=("regularized", "recursive"), default="regularized")
    parser.add_argument("--ib-iterations", type=int, default=3)
    parser.add_argument("--out", type=Path, help="new output directory")
    parser.add_argument("--estimate", action="store_true", help="print settings, steps and grid allocation only")
    args = parser.parse_args()
    if not args.estimate and args.out is None:
        parser.error("choose a new output directory with --out")
    if (args.cells<6 or min(args.upstream, args.downstream, args.height)<2 or args.span<1
            or not 0<args.mach<=.1 or not args.end>=1./args.cells or not args.average_after>=0):
        parser.error("invalid spacing, domain, Mach number or time")
    run(args)
