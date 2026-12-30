"""Compare synchronous 2:1 overlap to the same fine-grid time step everywhere.

Each action except report writes a fresh child of --out. The heave action
takes --grid so each matched run can be scheduled independently. The report
requires all actions at both scales, plus both heave grids. No solver parameter
is obtained by fitting the uniform control.
"""
import argparse
import csv
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from astra_les import Flow
from refined_les import RefinedFlow
from surface_study import cyclic_motion, wing


C = 1./np.sqrt(3.)
FILES = ("Makefile", "astra_les.py", "refined_les.py", "flow.cpp", "lattice.h", "radiation.h",
         "reflux.h", "refinement.h", "trace.h", "skin.h", "surface.h",
         "surface_study.py", "refinement_study.py", "refinement_gust.py", "build/libastra_les.so")


def hashes():
    root = Path(__file__).resolve().parent
    return {k: hashlib.sha256((root/k).read_bytes()).hexdigest() for k in FILES}


def write(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False, default=float)+"\n")


def table(path, rows):
    with path.open("w", newline="") as f:
        out = csv.DictWriter(f, rows[0].keys())
        out.writeheader()
        out.writerows(rows)


def relative(a, b):
    return float(np.linalg.norm(a-b)/np.linalg.norm(b))


def rms(a):
    return float(np.sqrt(np.mean(a*a)))


def run_grid(shape, tile, scale, velocity, density, base, duration, threads, *,
             nu=2.4e-5, cs=.16, probes=None):
    """Run a non-forced periodic pair with matching physical scales."""
    cfg = dict(shape=shape, dx=1./scale, dt=1./scale, rho=1., nu=nu, velocity=base, cs=cs,
               collision="recursive", boundary="periodic", threads=threads)
    steps = round(duration*scale)
    if steps % 2 != 0:
        raise ValueError("end on a synchronized pair")
    out = dict(options=cfg, fine_box=tile, steps=steps)
    states = []
    traces = []
    for refined in (False, True):
        extra = dict(fine_box=tile) if refined else {}
        with (RefinedFlow if refined else Flow)(**cfg, **extra) as f:
            f.initialize(velocity, density)
            series = []
            if refined:
                info = f.integrals()
                m0 = info["mass_kg"]
                p0 = np.asarray(info["momentum_kg_m_s"])
                mass_error = impulse = discrepancy_p = discrepancy_u = flux_mass = 0.
            for t in range(1, steps+1):
                f.trial()
                f.commit()
                if probes is not None:
                    obs = f.probes(probes)
                    series.append(np.column_stack((obs["pressure"], obs["velocity"])))
                if refined and t % 2 == 0:
                    d = f.interface_diagnostics()
                    discrepancy_p = max(discrepancy_p, d["pressure_max"])
                    discrepancy_u = max(discrepancy_u, d["velocity_max"])
                    flux_mass = max(flux_mass, abs(d["flux_mass_kg"]))
                if refined and (t % (2*max(1, steps//24)) in (0, 1) or t == steps):
                    s = f.integrals()
                    mass_error = max(mass_error, abs(s["mass_kg"]-m0)/m0)
                    impulse = max(impulse, np.linalg.norm(s["momentum_kg_m_s"]-p0)/m0)
            states.append(f.fields())
            traces.append(np.array(series))
            if refined:
                out.update(mass_fraction=mass_error, impulse_fraction=impulse,
                           peak_overlap_Pa=discrepancy_p, peak_overlap_m_s=discrepancy_u,
                           peak_flux_correction_kg=flux_mass)
    a, b = states
    du0 = a["velocity"]-base
    if np.any(du0):
        out["relative_l2_velocity"] = relative(b["velocity"]-base, du0)
    if np.max(abs(a["pressure"])) > 1.e-12:
        out["relative_l2_pressure"] = relative(b["pressure"], a["pressure"])
    return out, states, traces


def pulse(path, n, threads):
    """Right-going Gaussian, either fine to coarse or coarse to fine."""
    shape = (384*n, 1, 8)
    x = np.arange(shape[0])[:, None, None]/n
    tile = ((112*n, 0, 0), (272*n, 0, 7))
    speed = .06
    base = (speed, 0., 0.)
    rows = {}
    for direction, start, source, target in [("out", 192, 232, 324), ("in", 40, 76, 164)]:
        density = np.broadcast_to(1.+1.e-4*np.exp(-.5*((x-start)/10.)**2), shape)
        velocity = np.zeros(shape+(3,))
        velocity[..., 0] = speed+C*np.log(density)
        probes = [(source*n, 0, 0), (target*n, 0, 0)]
        out, _, traces = run_grid(shape, tile, n, velocity, density, base, 288, threads,
                                  probes=probes)
        t = np.arange(1, len(traces[0])+1)/n
        history = {"time_s": t}
        for key, values in zip(("uniform", "refined"), traces):
            dr = C*np.log1p(3.*values[:, :, 0])
            u = values[:, :, 1]-speed
            history[key+"_incident"] = u[:, 0]+dr[:, 0]
            history[key+"_reflected"] = u[:, 0]-dr[:, 0]
            history[key+"_transmitted"] = u[:, 1]+dr[:, 1]
        late = (t > 118) & (t < 261)
        reflected = history["refined_reflected"][late]
        ref = history["uniform_reflected"][late]
        inc = np.max(history["uniform_incident"])
        tp = history["refined_transmitted"]
        tr = history["uniform_transmitted"]
        def centre(a):
            return np.sum(a*a*t)/np.sum(a*a)
        out.update(direction=direction, gaussian_width_m=10., centre_m=start,
                   incident_probe_m=source, transmitted_probe_m=target,
                   uniform_minus_fraction=np.max(abs(ref))/inc,
                   refined_minus_fraction=np.max(abs(reflected))/inc,
                   reflected_fraction=np.max(abs(reflected-ref))/inc,
                   transmitted_peak_change=np.max(tp)/np.max(tr)-1.,
                   delay_s=centre(tp)-centre(tr), transmitted_relative_l2=relative(tp, tr))
        np.savetxt(path/(direction+".csv"), np.column_stack(list(history.values())), delimiter=",",
                   comments="", header=",".join(history), fmt="%.12g")
        rows[direction] = out
    return rows


def shear(path, n, threads):
    """Advected sinusoid with exact constant-viscosity solution and an SGS control."""
    shape = (128*n, 1, 8)
    x = np.arange(shape[0])/n
    tile = ((24*n, 0, 0), (96*n, 0, 7))
    speed, amplitude = .0625, .005
    base = (speed, 0., 0.)
    w = np.pi/64.
    velocity = np.broadcast_to(base, shape+(3,)).copy()
    velocity[..., 2] = amplitude*np.sin(w*x)[:, None, None]
    nu = .02
    duration = 1024
    out, states, _ = run_grid(shape, tile, n, velocity, None, base, duration, threads, nu=nu, cs=0.)
    def pressure(metrics, pair):
        # The exact pressure perturbation is zero. Do not use a relative error
        # with roundoff or compressibility as the denominator.
        metrics.pop("relative_l2_pressure", None)
        metrics["peak_pressure_difference_Pa"] = np.max(abs(pair[1]["pressure"]-pair[0]["pressure"]))
    pressure(out, states)
    exact = amplitude*np.exp(-nu*w**2*duration)*np.sin(w*(x-speed*duration))
    profiles = {"x_m": x, "exact_m_s": exact}
    for name, a in zip(("uniform", "refined"), states):
        z = a["velocity"][:, 0, 0, 2]
        profiles[name+"_m_s"] = z
        coeff = np.dot(z, np.exp(-1j*w*x))/np.dot(exact, np.exp(-1j*w*x))
        out[name] = dict(analytic_relative_l2=relative(z, exact),
                         amplitude_error=abs(coeff)-1., phase_error_deg=np.angle(coeff, deg=True))
    cs = .16
    for end in (64, 1024):
        info, states, _ = run_grid(shape, tile, n, velocity, None, base, end, threads, nu=.002, cs=cs)
        pressure(info, states)
        for zone, step, ids in [("fine", 1, np.arange(24*n+8, 96*n-7)),
                                ("coarse", 2, np.arange(96*n+8, 128*n-2, 2))]:
            a = states[1]
            z = a["velocity"][:, 0, 0, 2]
            h = step/n
            strain = abs(z[ids+step]-z[ids-step])/(2.*h)
            measured = a["nu_sgs"][ids, 0, 0]
            info[zone+"_model_relative_l2"] = relative(measured, (cs*h)**2*strain)
            tau0 = .5+3.*.002/h
            info[zone+"_molecular_retention"] = abs(1.-1./tau0)**round(end/h)
        out["sgs_"+str(end)] = info
    profiles["nu_sgs_uniform_m2_s"] = states[0]["nu_sgs"][:, 0, 0]
    profiles["nu_sgs_refined_m2_s"] = states[1]["nu_sgs"][:, 0, 0]
    np.savetxt(path/"shear.csv", np.column_stack(list(profiles.values())), delimiter=",",
               comments="", header=",".join(profiles), fmt="%.12g")
    return out


def vortex(path, n, threads):
    """Convect a smooth isothermal circular vortex across the downstream interface."""
    shape = (160*n, 1, 80*n)
    tile = ((32*n, 0, 0), (96*n, 0, shape[2]-1))
    speed, a, radius = .06, .01, 7.
    base = (speed, 0., 0.)
    x = (np.arange(shape[0])[:, None, None]/n-58.)/radius
    z = (np.arange(shape[2])[None, None, :]/n-40.)/radius
    b = a*np.exp(-.5*(x*x+z*z))
    density = np.exp(-1.5*b*b)
    velocity = np.zeros(shape+(3,))
    velocity[..., 0], velocity[..., 2] = speed-z*b, x*b
    probes = [(96*n, 0, 0), (96*n, 0, 40*n), (130*n, 0, 40*n)]
    out, states, series = run_grid(shape, tile, n, velocity, density, base, 1200, threads,
                                   probes=probes)
    diff = states[1]["pressure"]-states[0]["pressure"]
    p0 = (1.-np.min(density))/3.
    pfar = series[1][:, 0, 0]-series[0][:, 0, 0]
    out.update(radius_m=radius, core_pressure_Pa=p0, pressure_linf_over_core=np.max(abs(diff))/p0,
               far_field_rms_over_core=rms(pfar)/p0, far_field_peak_over_core=np.max(abs(pfar))/p0)
    x = np.arange(shape[0])/n
    lines = [x]
    for a in states:
        lines.extend((a["velocity"][:, 0, 40*n, 2], a["pressure"][:, 0, 40*n]))
    np.savetxt(path/"vortex.csv", np.column_stack(lines), delimiter=",", comments="",
               header="x_m,uniform_m_s,uniform_Pa,refined_m_s,refined_Pa", fmt="%.12g")
    return out


def wake(path, n, threads):
    """A parallel Gaussian momentum deficit is pressure-neutral in the continuum.

    It straddles both refinement planes, isolating transverse under-resolution
    without an immersed body, incidence, inflow or outlet. Pressure error is
    normalized by the dynamic pressure, not the near-zero exact value.
    """
    shape = (128*n, 1, 64*n)
    tile = ((26*n, 0, 0), (84*n, 0, shape[2]-1))
    speed, amplitude = .06, .025
    base = (speed, 0., 0.)
    dynamic = .5*speed**2
    rows, profile = [], {}
    for sigma, phase in ((1.5, 0.), (1.5, .5), (1.5, 1.), (3., .5), (6., .5)):
        z = np.arange(shape[2])/n-32.-phase
        u = np.zeros(shape+(3,))
        u[..., 0] = speed-amplitude*np.exp(-.5*(z/sigma)**2)
        out, states, _ = run_grid(shape, tile, n, u, None, base, 320, threads, nu=.00096, cs=0.)
        a, b = states
        p = (b["pressure"]-a["pressure"])/dynamic
        if phase == .5:
            profile[str(sigma)] = np.max(abs(p), axis=(1, 2))
        out.pop("relative_l2_pressure", None)
        out.update(width_m=sigma, offset_m=phase, uniform_peak_cp=np.max(abs(a["pressure"]))/dynamic,
                   exit_peak_cp=np.max(abs(p[78*n:87*n])), inlet_peak_cp=np.max(abs(p[24*n:34*n])),
                   centre_peak_cp=np.max(abs(p[49*n:61*n])), peak_cp=np.max(abs(p)),
                   transverse_peak_fraction=np.max(abs(b["velocity"][..., 2]))/speed)
        rows.append(out)
    x = np.arange(shape[0])/n
    np.savetxt(path/"profile.csv", np.column_stack([x, *profile.values()]), delimiter=",",
               comments="", header="x_m,peak_1p5m,peak_3m,peak_6m", fmt="%.12g")
    return rows


def corner(path, n, threads):
    """Oblique plane sound through the faces, edges and corners of a 3-D tile."""
    shape = (56*n, 40*n, 40*n)
    tile = ((12*n, 6*n, 6*n), (44*n, 34*n, 34*n))
    wave = 2.*np.pi/np.array([56., 40., 40.])
    unit = wave/np.linalg.norm(wave)
    base = (.04, .01, .005)
    xyz = np.ogrid[:shape[0], :shape[1], :shape[2]]
    phi = sum(w*x/n for w, x in zip(wave, xyz))
    density = 1.+1.e-4*np.sin(phi)
    velocity = np.log(density)[..., None]*(C*unit)+base
    probes = [(x*n, y*n, z*n) for x, y, z in ((12, 6, 6), (16, 10, 10), (28, 20, 20))]
    out, states, traces = run_grid(shape, tile, n, velocity, density, base, 120, threads,
                                   probes=probes)
    p, q = [s["pressure"] for s in states]
    out["linf_pressure_over_max"] = np.max(abs(q-p))/np.max(abs(p))
    out["probe_l2"] = [relative(traces[1][:, j, 0], traces[0][:, j, 0]) for j in range(3)]
    out["probes"] = probes
    np.savetxt(path/"corner.csv", np.column_stack([np.arange(1, len(traces[0])+1)/n,
               traces[0][:, :, 0], traces[1][:, :, 0]]), delimiter=",", comments="",
               header="time_s,U_outer,U_inner,U_body,R_outer,R_inner,R_body", fmt="%.12g")
    return out


def noise(path, n, threads):
    """Small random fluctuations at the low-viscosity operating point."""
    shape = (40, 32, 32)
    tile = ((6, 6, 6), (32, 24, 24))
    rows = []
    for v in ((0., 0., 0.), (.06, 0., 0.), (.048, .02, -.016)):
        with RefinedFlow(shape, 1., 1., 1., 2.e-5, velocity=v, boundary="periodic",
                         collision="recursive", cs=.16, threads=threads, fine_box=tile) as f:
            rng = np.random.default_rng(1)
            f.initialize(rng.normal(0., 1.e-5, shape+(3,))+v, rng.normal(1., 2.e-5, shape))
            cfg = asdict(f.config)
            initial = f.integrals()
            samples = []
            for j in range(2001):
                if j in (0, 2, 20, 100, 300, 1000, 2000):
                    a, b = f.fields(), f.integrals()
                    dm = b["mass_kg"]/initial["mass_kg"]-1.
                    dp = np.asarray(b["momentum_kg_m_s"])-initial["momentum_kg_m_s"]
                    samples.append(dict(step=j, peak_speed_delta=np.max(abs(a["velocity"]-v)),
                                        peak_pressure=np.max(abs(a["pressure"])),
                                        mass_fraction=dm, impulse_fraction=np.linalg.norm(dp)/b["mass_kg"]))
                if j < 2000:
                    f.trial()
                    f.commit()
            rows.append(dict(options=cfg, samples=samples))
    return rows


def heave(path, grid, threads):
    """Matched rigid 3-D heave in moving air and a sinusoidal transverse gust."""
    dx = .005
    dt = dx*.06/7.5
    force_scale = .5*1.2*7.5**2*.08*.16
    p, tri = wing()
    extra = dict(fine_box=((12, 4, 10), (66, 58, 38))) if grid == "refined" else {}
    solver = RefinedFlow if grid == "refined" else Flow
    with solver((97, 64, 48), dx, dt, 1.2, 1.5e-5, boundary="radiation", velocity=(7.5, 0., 0.),
                origin=(-24*dx, -15.5*dx, -23.5*dx), cs=.16, collision="recursive",
                threads=threads, ramp_steps=800, gust_amplitude=.3, gust_frequency=37.5, **extra) as f:
        out = dict(options=asdict(f.config), force_scale_N=force_scale,
                   grid_bytes=solver.grid_bytes(f.shape, f.config.boundary, **extra))
        rows = []
        for period in cyclic_motion(f, p, tri, section=False, amplitude=.65*dx, period=666,
                                    cycles=3, reference=force_scale):
            print("accepted", f.step, flush=True)
            rows.extend(period)
        table(path/"heave.csv", rows)
        if extra:
            out["final_interface"] = f.interface_diagnostics()
    return out


def heave_comparison(root):
    reports = [json.loads((root/("heave-"+name)/"summary.json").read_text())
               for name in ("uniform", "refined")]
    lhs, rhs = [dict(r["results"]["options"]) for r in reports]
    rhs.pop("fine_box")
    if lhs != rhs:
        raise ValueError("heave options do not match")
    a, b = [np.genfromtxt(root/("heave-"+name)/"heave.csv", delimiter=",", names=True)
            for name in ("uniform", "refined")]
    if (len(a) != 1998 or len(b) != len(a) or
            not all(np.array_equal(a[k], b[k]) for k in
                    ("step", "z_m", "speed_m_s", "cover", "expose", "links", "solid"))):
        raise ValueError("incomplete or mismatched motion or wall occupancy")
    a, b = a[-666:], b[-666:]
    wa, wb = a["wall_work_J"], b["wall_work_J"]
    phase = np.exp(-2j*np.pi*a["phase"])
    ratio = np.dot(b["fz"], phase)/np.dot(a["fz"], phase)
    return dict(lift_relative_l2=relative(b["fz"], a["fz"]),
                drag_relative_l2=relative(b["fx"], a["fx"]),
                lift_peak_difference=np.max(abs(b["fz"]-a["fz"])),
                lift_amplitude_change=abs(ratio)-1., phase_change_deg=np.angle(ratio, deg=True),
                uniform_work_J=wa.sum(), refined_work_J=wb.sum(),
                absolute_work_J=np.sum(abs(wa)), work_normalized=abs(wb.sum()-wa.sum())/np.sum(abs(wa)),
                covers=int(a["cover"].sum()), exposures=int(a["expose"].sum()))


def main():
    studies = dict(pulse=pulse, shear=shear, vortex=vortex, corner=corner, noise=noise, wake=wake)
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("case", choices=(*studies, "heave", "report"))
    cli.add_argument("--scale", choices=(1, 2), type=int, default=1)
    cli.add_argument("--grid", choices=("uniform", "refined"), default="refined")
    cli.add_argument("--threads", type=int, default=1)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    if args.case == "report":
        from refinement_report import report
        report(args.out)
        return
    if args.case in ("heave", "noise") and args.scale != 1:
        raise ValueError("heave and noise have fixed resolution")
    name = ("heave-"+args.grid if args.case == "heave" else
            "noise" if args.case == "noise" else args.case+str(args.scale))
    path = args.out/name
    path.mkdir(exist_ok=False, parents=True)
    identities = hashes()
    start = time.perf_counter()
    if args.case == "heave":
        out = heave(path, args.grid, args.threads)
    else:
        out = studies[args.case](path, args.scale, args.threads)
    elapsed = time.perf_counter()-start
    if identities != hashes():
        raise RuntimeError("the solver changed during the comparison")
    write(path/"summary.json", dict(case=name, seconds=elapsed, sha256=identities, results=out))
    print(name, f"{elapsed:.3f} s", flush=True)


if __name__ == "__main__":
    main()
