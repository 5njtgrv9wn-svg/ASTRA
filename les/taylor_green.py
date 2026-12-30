"""Periodic three-dimensional Taylor–Green benchmark at Re = 1600.

The box side is 2π, the reference length, speed and density are all 1.
Sample every 0.05 convective times. The comparison curve is digitized
from the 768³ pseudo-spectral result of van Rees et al. (2011), Fig. 8.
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


def initialize(flow):
    x, y, z = np.ogrid[:flow.shape[0], :flow.shape[1], :flow.shape[2]]
    x, y, z = (q*flow.dx-math.pi for q in (x, y, z))
    u = np.zeros(flow.shape+(3,))
    u[..., 0] = np.sin(x)*np.cos(y)*np.cos(z)
    u[..., 1] = -np.cos(x)*np.sin(y)*np.cos(z)
    pressure = (np.cos(2*x)+np.cos(2*y))*(np.cos(2*z)+2)/16
    # Isothermal equation of state. Pressure departures give O(Ma²) density changes.
    flow.initialize(u, 1. + 3.*(flow.dt/flow.dx)**2*pressure)


def enstrophy(u, rho, h):
    """Density-weighted volume mean of |curl u|² / 2, fourth-order periodic gradients."""
    def gradient(a, axis):
        return (8*(np.roll(a, -1, axis)-np.roll(a, 1, axis))
                - np.roll(a, -2, axis)+np.roll(a, 2, axis))/(12*h)

    result = 0.
    for j, k in [(1, 2), (2, 0), (0, 1)]:
        curl = gradient(u[..., k], j)-gradient(u[..., j], k)
        result += 0.5*np.mean(rho*curl**2)
    return float(result)


def sample(flow, include_enstrophy):
    f = flow.fields()
    r, u, sgs = f["density"], f["velocity"], f["nu_sgs"]
    speed2 = np.einsum("...i,...i->...", u, u)
    return dict(step=flow.step, time=flow.time, kinetic_energy=float(.5*np.mean(r*speed2)),
                dissipation=None, enstrophy=enstrophy(u, r, flow.dx) if include_enstrophy else None,
                mass_error=float(np.mean(r)-1.), peak_mach=math.sqrt(3.*np.max(speed2))*flow.dt/flow.dx,
                nu_sgs_mean=float(np.mean(sgs)), nu_sgs_max=float(np.max(sgs)))


def write_table(path, rows):
    with path.open("w", newline="") as dest:
        writer = csv.DictWriter(dest, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def compare(rows, out):
    t = np.array([r["time"] for r in rows])
    energy = np.array([r["kinetic_energy"] for r in rows])
    epsilon = -np.gradient(energy, t, edge_order=2)
    for row, d in zip(rows, epsilon):
        row["dissipation"] = float(d)
    write_table(out/"history.csv", rows)
    source = Path(__file__).resolve().with_name("reference_tgv.csv")
    ref_t, ref_eps = np.loadtxt(source, delimiter=",", skiprows=1, unpack=True)
    estimate = np.interp(ref_t, t, epsilon)
    # The analytical t=0 derivative does not include the equilibrium start-up transient.
    # Report t=0 separately and use the other 14 points for the RMS discrepancy.
    errors = estimate-ref_eps
    write_table(out/"comparison.csv",
                [dict(time=a, figure=b, solution=c, difference=d)
                 for a, b, c, d in zip(ref_t, ref_eps, estimate, errors)])
    peak = 1+int(np.argmax(epsilon[1:]))
    return dict(peak_time=float(t[peak]), peak_dissipation=float(epsilon[peak]),
                initial_energy=float(energy[0]), final_energy=float(energy[-1]),
                initial_enstrophy=rows[0]["enstrophy"], final_enstrophy=rows[-1]["enstrophy"],
                max_abs_mass_error=max(abs(r["mass_error"]) for r in rows),
                max_mach=max(r["peak_mach"] for r in rows),
                peak_mean_nu_sgs=max(r["nu_sgs_mean"] for r in rows),
                rms_epsilon_error=float(np.sqrt(np.mean(errors[1:]**2))),
                comparison_samples=int(len(errors)-1))


def run(cells, threads, cs, out, collision="regularized", *, sgs="smagorinsky", cw=None,
        hrr=None, observe=None):
    out.mkdir(parents=True, exist_ok=False)
    dx = 2*math.pi/cells
    stride = math.ceil(1/dx)
    dt = .05/stride
    started = time.monotonic()
    with Flow(shape=(cells,)*3, dx=dx, dt=dt, rho=1., nu=1./1600, origin=(-math.pi,)*3,
              cs=cs, boundary="periodic", threads=threads, collision=collision,
              sgs=sgs, cw=cw, hrr=hrr) as flow:
        initialize(flow)
        rows = [sample(flow, True)]
        for i in range(1, 201):
            for _ in range(stride):
                flow.trial()
                flow.commit()
                if observe is not None:
                    observe(flow)
            rows.append(sample(flow, i % 20 == 0))
            if i % 20 == 0:
                print(f"t={flow.time:4.1f} K={rows[-1]['kinetic_energy']:.7f} "
                      f"elapsed={time.monotonic()-started:.1f} s", flush=True)
        result = compare(rows, out)
        result.update(config=asdict(flow.config), steps=flow.step,
                      elapsed_s=time.monotonic()-started,
                      grid_bytes=flow.grid_bytes(flow.shape, sgs=sgs, hrr=hrr))
    text = json.dumps(result, indent=2, allow_nan=False)
    (out/"summary.json").write_text(text+"\n")
    print(text)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=32, help="points per axis")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--cs", type=float, default=.16)
    parser.add_argument("--sgs", choices=("smagorinsky", "wale"), default="smagorinsky")
    parser.add_argument("--cw", type=float, help="WALE coefficient, requires --sgs wale --cs 0")
    parser.add_argument("--hrr", choices=("defect",), help="experimental recursive WALE stress blend")
    parser.add_argument("--collision", choices=("regularized", "recursive"), default="regularized")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args()
    run(args.cells, args.threads, args.cs, args.out, args.collision, sgs=args.sgs, cw=args.cw,
        hrr=args.hrr)
