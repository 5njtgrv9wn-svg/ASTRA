"""Compare a pressure outlet with the isothermal radiation boundary.

All lengths, times, speeds and densities use dx=dt=rho0=1 in the SI API.
The pulse, gust and vortex use separate extended-domain solutions as references.
No wing data or structural model enters these cases. Run with one worker.
"""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from astra_les import Flow


C = 1./math.sqrt(3.)
MODES = ("open", "radiation")


def write_table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def rms(a):
    return float(np.sqrt(np.mean(a*a)))


def peak(a):
    return float(np.abs(a).max())


def duct(length, speed, boundary, nu=.002, **options):
    return Flow((length+1, 1, 4), 1., 1., 1., nu, velocity=(speed, 0., 0.),
                cs=0., boundary=boundary, **options)


def pulse(length, speed, collision="regularized"):
    """Right-travelling simple wave. A probe records both passes at 5L/8."""
    steps = round(1.55*length/C)
    amplitude = .001

    def trace(extent, boundary):
        with duct(extent, speed, boundary, collision=collision) as flow:
            width = length/30.
            x = (np.arange(extent+1)[:, None, None]-.25*length)/width
            envelope = np.where(abs(x)<=6., np.exp(-.5*x*x), 0.)
            rho = np.broadcast_to(1.+amplitude*envelope, flow.shape)
            u = np.zeros(flow.shape+(3,))
            u[..., 0] = speed+C*np.log(rho)
            flow.initialize(u, rho)
            site = np.array([[5*length//8, 0, 0]])
            history = np.empty(steps)
            for k in range(steps):
                flow.trial()
                flow.commit()
                history[k] = flow.probes(site)["pressure"][0]/(C*C*amplitude)
            return history

    # The packet has compact support ending at 0.45L. At most one lattice
    # interval per step can be crossed in the interior. For these lengths no
    # reflected signal can return from the reference outlet during the record.
    reference = trace(2*length, "open")
    records = {mode: trace(length, mode) for mode in MODES}
    rows = []
    for mode, p in records.items():
        error = p-reference
        rows.append(dict(length=length, mean_speed=speed, mach=speed/C, outlet=mode,
                         steps=steps, incident_peak=peak(reference),
                         echo_peak_ratio=peak(error)/peak(reference),
                         echo_norm_ratio=rms(error)/rms(reference),
                         echo_peak_step=int(np.abs(error).argmax())+1))
    return rows, dict(reference=reference, **records)


def transient(length, speed, ramp, collision="regularized"):
    """Quarter-wave pressure disturbance or half-cosine velocity ramp from rest."""
    periods = 40 if ramp else 16
    steps = round(periods*length/C)
    time = C*np.arange(1, steps+1)/length
    amplitude = .001
    rows, history = [], {}
    for mode in MODES:
        with duct(length, speed, mode, ramp_steps=round(2.5*length/C) if ramp else 0,
                  collision=collision) as flow:
            if not ramp:
                x = np.arange(length+1)[:, None, None]/length
                rho = np.broadcast_to(1.+amplitude*np.cos(.5*math.pi*x), flow.shape)
                u = np.zeros(flow.shape+(3,))
                u[..., 0] = speed
                flow.initialize(u, rho)
            site = np.array([[length//8, 0, 0]])
            p = np.empty(steps)
            for k in range(steps):
                flow.trial()
                flow.commit()
                p[k] = flow.probes(site)["pressure"][0]/(C*C)
            end = flow.fields()
            history[mode] = p
            rows.append(dict(start="ramp" if ramp else "quarter_wave", length=length,
                             mean_speed=speed, outlet=mode, steps=steps,
                             peak_density_at_probe=peak(p),
                             late_rms_at_probe=rms(p[time>=periods-8]),
                             final_max_density_error=peak(end["density"]-1.),
                             final_max_speed_error=peak(end["velocity"][..., 0]-speed)))
    return rows, dict(crossings=time, **history)


def packet(collision="regularized"):
    """Localized 3-D pressure perturbation, including oblique incidence."""
    length, span, steps = 64, 40, 80
    speed, amplitude = .05, .001
    sites = np.indices((1, span, span)).reshape(3, -1).T
    sites[:, 0] = length-10

    def trace(extent, mode):
        with Flow((extent+1, span, span), 1., 1., 1., .002, velocity=(speed, 0., 0.),
                  boundary=mode, cs=0., collision=collision) as flow:
            x, y, z = np.ogrid[:extent+1, :span, :span]
            r2 = (x-44.)**2+(y-19.5)**2+(z-19.5)**2
            rho = 1.+np.where(r2<18.**2, amplitude*np.exp(-r2/18.), 0.)
            u = np.zeros(flow.shape+(3,))
            u[..., 0] = speed
            flow.initialize(u, rho)
            p = np.empty((steps, len(sites)))
            for k in range(steps):
                flow.trial()
                flow.commit()
                p[k] = flow.probes(sites)["pressure"]/(C*C*amplitude)
            return p

    reference = trace(144, "open")
    rows = []
    for mode in MODES:
        error = trace(length, mode)-reference
        rows.append(dict(outlet=mode, length=length, x=length-10, span=span, steps=steps,
                         echo_peak_ratio=peak(error)/peak(reference),
                         echo_norm_ratio=rms(error)/rms(reference)))
    return rows


def gust(collision="regularized"):
    """A finite two-cycle inlet velocity disturbance tangent to the outlet."""
    length, speed, amplitude, steps = 80, .06, .004, 4100

    def trace(extent, mode):
        with duct(extent, speed, mode, nu=.003, gust_amplitude=amplitude,
                  gust_frequency=.001, gust_cycles=2, collision=collision) as flow:
            result = np.empty((steps, 2))
            site = np.array([[length, 0, 0]])
            for k in range(steps):
                flow.trial()
                flow.commit()
                f = flow.probes(site)
                result[k] = f["velocity"][0, 2]/amplitude, f["pressure"][0]
            return result

    reference = trace(2200, "open")
    rows = []
    for mode in MODES:
        record = trace(length, mode)
        rows.append(dict(outlet=mode, velocity_norm_ratio=rms(record[:, 0]-reference[:, 0]) /
                         rms(reference[:, 0]), peak_pressure_over_dynamic=peak(record[:, 1])/(.5*speed**2),
                         first_peak_step=int(record[:2100, 0].argmax())+1,
                         reference_peak_step=int(reference[:2100, 0].argmax())+1))
    return rows


def vortex(collision="regularized"):
    """Convect a pressure-balanced vortex across the outlet and compare two cuts."""
    length, speed, radius, amplitude = 120, .04, 6., .025
    steps, stride = 1500, 5
    cuts = [length, length-24]

    def trace(extent, mode):
        with Flow((extent+1, 1, 64), 1., 1., 1., .002, velocity=(speed, 0., 0.),
                  boundary=mode, cs=0., collision=collision) as flow:
            x, _, z = np.ogrid[:extent+1, :1, :64]
            x, z = (x-90.)/radius, (z-31.5)/radius
            core = amplitude*np.exp(-.5*(x*x+z*z))
            u = np.zeros(flow.shape+(3,))
            u[..., 0], u[..., 2] = speed-z*core, x*core
            flow.initialize(u, np.exp(-.5*(core/C)**2))
            sites = np.array([[i, 0, k] for i in cuts for k in range(64)])
            result = np.empty((steps//stride, len(cuts), 64, 3))
            for step in range(1, steps+1):
                flow.trial()
                flow.commit()
                if step%stride:
                    continue
                p = flow.probes(sites)
                xz = p["velocity"][:, (0, 2)]-(speed, 0.)
                row = np.column_stack((xz, p["pressure"]/(.5*amplitude**2)))
                result[step//stride-1] = row.reshape(len(cuts), 64, 3)
            return result

    reference = trace(920, "open")
    rows = []
    for mode in MODES:
        error = trace(length, mode)-reference
        for i, x in enumerate(cuts):
            rows.append(dict(outlet=mode, x=x, velocity_norm_ratio=rms(error[:, i, :, :2]) /
                             rms(reference[:, i, :, :2]), pressure_rms_over_head=rms(error[:, i, :, 2]),
                             pressure_peak_over_head=peak(error[:, i, :, 2])))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collision", choices=("regularized", "recursive"), default="regularized")
    parser.add_argument("--out", type=Path, required=True, help="new directory")
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=False)
    pulses = []
    for length in (96, 192, 384):
        for speed in (0., .05, .09):
            rows, record = pulse(length, speed, args.collision)
            pulses.extend(rows)
            if length==192 and speed==.05:
                write_table(out/"pulse_trace.csv",
                            [dict(step=k+1, **{name: a[k] for name, a in record.items()})
                             for k in range(len(record["reference"]))])
    write_table(out/"pulse.csv", pulses)
    transients = []
    for ramp in (False, True):
        rows, record = transient(96, .05, ramp, args.collision)
        transients.extend(rows)
        write_table(out/("ramp_trace.csv" if ramp else "mode_trace.csv"),
                    [dict(step=k+1, **{name: a[k] for name, a in record.items()})
                     for k in range(0, len(record["crossings"]), 8)])
    write_table(out/"transient.csv", transients)
    write_table(out/"packet.csv", packet(args.collision))
    write_table(out/"gust.csv", gust(args.collision))
    write_table(out/"vortex.csv", vortex(args.collision))
    (out/"summary.json").write_text(json.dumps(dict(config=dict(collision=args.collision)))+"\n")
    print(f"Outlet comparisons saved in {out}")


if __name__ == "__main__":
    main()
