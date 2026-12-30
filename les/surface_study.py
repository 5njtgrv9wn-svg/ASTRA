"""Sharp moving walls. Deterministic physical cases, with optional plots.

Run --help for the independent cases. Each case writes into a fresh child
directory under --out. The report reads those files without running ASTRA.
"""
import argparse
import csv
from dataclasses import asdict
import json
import math
from pathlib import Path

import numpy as np

from astra_les import Flow


# Table 1, fine mesh, numerical reference. See SURFACE.md for convention and
# differences in domain boundaries. These values are never used to advance flow.
CYLINDER_REFERENCE = (2.043, 1.433)


def box(lo, hi, *, section=False):
    """Triangulate a cuboid with outward normals. Drop both y caps in 2-D."""
    p = np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1])
                  for z in (lo[2], hi[2])], dtype=float)
    quads = np.array([[0, 1, 3, 2], [4, 6, 7, 5], [0, 2, 6, 4],
                      [1, 5, 7, 3], [0, 4, 5, 1], [2, 3, 7, 6]])
    if section:
        quads = quads[:4]
    return p, quads[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)


def ring(radius, dx, sides):
    """Homogeneous periodic cylinder, spanning a single lattice interval."""
    a = np.arange(sides)*2*np.pi/sides
    p = np.empty((2*sides, 3))
    p[:sides] = np.column_stack((radius*np.cos(a), np.full(sides, -.5*dx), radius*np.sin(a)))
    p[sides:] = p[:sides] + [0., dx, 0.]
    i = np.arange(sides)
    following = (i+1) % sides
    quads = np.column_stack((i, i+sides, following+sides, following))
    return p, quads[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)


def periodic_budget(velocity=(.03, .01, -.03), *, ratio=1., disturbed=True,
                    steps=80, collision="recursive", interior=False):
    """Translate through or carry a fluid. Check all three SI budgets from fields."""
    U = np.asarray(velocity)
    shape = (24, 19, 28)
    p, tri = box((6., 7., 10.), (12., 11., 12.5))
    with Flow(shape, .03, .001, 3.4, .002, boundary="periodic", collision=collision) as flow:
        speed = flow.dx/flow.dt
        base = np.zeros(shape+(3,)) + U
        density = np.full(shape, float(ratio))
        if disturbed:
            rng = np.random.default_rng(22336)
            base += .0004*rng.normal(size=base.shape)
            density += rng.uniform(-.0004, .0004, size=density.shape)
        flow.initialize(base*speed, density*flow.rho)
        flow.set_surface(p*flow.dx, tri, interior=interior)
        volume = flow.dx**3

        def state():
            exterior = ~flow.solid_mask()
            field = flow.fields()
            d = flow.diagnostics()
            r = field["density"][exterior]
            u = field["velocity"][exterior]
            if interior:
                mass = r.mean()*d["fluid_volume"]
            else:
                mass = (volume*r.sum() + d["surface_reference_density"] *
                        (np.sum(~exterior)*volume-d["solid_volume"]))
            momentum = volume*(u*r[:, None]).sum(axis=0)
            return mass, momentum, max(abs(r/flow.rho-ratio)), np.max(abs(u/speed-U))

        initial, P, _, _ = state()
        V = speed*(U + np.zeros_like(p))
        # Analytical uniform gauge load. Each linear triangle distributes one
        # third of its pressure resultant to each of its three nodes.
        a, b, c = (p[tri[:, k]]*flow.dx for k in range(3))
        pressure = (ratio-1.)*flow.rho*speed**2/3.
        expected = np.zeros_like(p)
        for ids in tri.T:
            np.add.at(expected, ids, -pressure*np.cross(b-a, c-a)/6.)
        if interior:
            expected *= -1.
        out = []
        for j in range(1, steps+1):
            force = flow.trial_surface((p+U*j)*flow.dx, V)
            flow.commit()
            d = flow.diagnostics()
            mass, new_P, dr, du = state()
            residual = new_P-P+force.sum(axis=0)*flow.dt-d["wall_transport_impulse"]
            work = flow.dt*np.sum(force*V)-d["ib_body_work"]
            out.append([d["covered_sites"], d["uncovered_sites"], abs(mass-initial),
                        np.linalg.norm(residual), abs(work), abs(d["wall_mass_error"]),
                        np.max(abs(force.sum(axis=0))), np.max(abs(force-expected)), dr, du])
            P = new_P
    a = np.array(out)
    return dict(collision=collision, density_ratio=ratio, disturbed=disturbed,
                ux=U[0], uy=U[1], uz=U[2], steps=steps,
                covers=int(a[:, 0].sum()), exposures=int(a[:, 1].sum()),
                max_mass_kg=max(a[:, 2]), max_impulse_Ns=max(a[:, 3]),
                max_work_J=max(a[:, 4]), max_uncompensated_kg=max(a[:, 5]),
                max_total_component_N=max(a[:, 6]),
                max_node_error_N="" if disturbed else max(a[:, 7]),
                max_density_ratio_error="" if disturbed else max(a[:, 8]),
                max_lattice_speed_error="" if disturbed else max(a[:, 9]))


def couette(n, *, collision="recursive", cs=0., sgs="smagorinsky", cw=None, report_sgs=False,
            hrr=None, observe=None):
    """Circular Couette flow. Unit inner radius and gap, one diffusion time."""
    dx = 1./n
    dt = dx**2
    nu = omega = .1
    A, B = -omega/3., 4.*omega/3.
    m = 7*n
    origin = (-3.5+.37*dx, 0., -3.5+.21*dx)
    steps = round(1./(dt*nu))
    a, ta = ring(1., dx, 24*n)
    b, tb = ring(2., dx, 48*n)
    c, tc = ring(2.5, dx, 48*n)
    faces = np.vstack((ta, tb[:, ::-1]+len(a), tc+len(a)+len(b)))
    points = np.vstack((a, b, c))
    v = np.zeros_like(points)
    v[:len(a), 0] = -omega*a[:, 2]
    v[:len(a), 2] = omega*a[:, 0]
    torque = -4.*np.pi*nu*B*dx
    x = origin[0]+dx*np.arange(m)[:, None, None]
    z = origin[2]+dx*np.arange(m)[None, None, :]
    r2 = x*x+z*z
    r = np.sqrt(r2)
    inside = (r > 1.) & (r < 2.)
    field = np.zeros((m, 1, m, 3))
    rot = np.where(inside, A+B/r2, 0.)
    field[..., 0], field[..., 2] = -z*rot, x*rot
    pressure = np.where(inside, .5*A**2*(r2-1)+2*A*B*np.log(r)-.5*B*B*(1./r2-1.), 0.)
    density = 1.+pressure*(3.*(dt/dx)**2)
    loads = []
    with Flow((m, 1, m), dx, dt, 1., nu, origin=origin, boundary="periodic",
              cs=cs, sgs=sgs, cw=cw, collision=collision, hrr=hrr) as flow:
        flow.initialize(field, density)
        flow.set_surface(points, faces, periodic_y=True)
        for _ in range(steps):
            force = flow.trial_surface(points, v)
            flow.commit()
            if observe is not None:
                observe(flow)
            d = flow.diagnostics()
            t = points[:, 0]*force[:, 2]-points[:, 2]*force[:, 0]
            loads.append((t[:len(a)].sum(), t[len(a):].sum(), d["ib_body_work"]))
        inner, outer, work = np.asarray(loads)[3*steps//4:].T
        final = flow.fields()
        u = final["velocity"]
        error = np.linalg.norm(u[inside]-field[inside])/np.linalg.norm(field[inside])
        extra = {}
        if report_sgs:
            active = inside & ~flow.solid_mask()
            ratio = final["nu_sgs"]/nu
            extra.update(inner_mean_sgs_ratio=ratio[active & (r<1.+dx)].mean(),
                         outer_mean_sgs_ratio=ratio[active & (r>2.-dx)].mean(),
                         gap_max_sgs_ratio=ratio[active].max())
    return dict(cells=n, steps=steps, collision=collision, velocity_l2=error,
                exact_torque_Nm=torque, inner_Nm=inner.mean(), outer_Nm=outer.mean(),
                torque_relative=inner.mean()/torque-1., work_ratio=work.mean()/(omega*dt*torque),
                torque_noise=np.std(inner/torque), links=d["links"], fallback=d["fallback_links"], **extra)


def harmonics(signal):
    """Retain raw force for fitting. Only use this decomposition for diagnostics."""
    spectrum = np.fft.rfft(signal)
    amplitude = 2.*abs(spectrum[1])/len(signal)
    spectrum[:11] = 0.
    high = np.fft.irfft(spectrum, n=len(signal))
    return dict(fundamental=amplitude, high_rms=np.std(high), high_peak=max(abs(high)),
                peak_jump=max(abs(np.diff(signal))))


def cyclic_motion(flow, p, triangles, *, section, amplitude, period, cycles, reference):
    """Prescribe motion from the negative extremum and write one row per accepted step."""
    omega = 2.*np.pi/(period*flow.dt)
    flow.set_surface(p+[0., 0., -amplitude], triangles, periodic_y=section)
    v = np.zeros_like(p)
    for cycle in range(1, cycles+1):
        rows = []
        for k in range(1, period+1):
            phase = 2.*np.pi*k/period
            dz = -amplitude*math.cos(phase)
            speed = amplitude*omega*math.sin(phase)
            v[:, 2] = speed
            force = flow.trial_surface(p+[0., 0., dz], v)
            flow.commit()
            d = flow.diagnostics()
            work = flow.dt*np.sum(v*force)
            if abs(work-d["ib_body_work"]) > 2.e-12*max(abs(work), flow.dt*reference):
                raise ArithmeticError("vertex work differs from accumulated wall work")
            fx, fy, fz = np.asarray(d["force"])/reference
            rows.append(dict(step=flow.step, cycle=cycle, phase=k/period, z_m=dz, speed_m_s=speed,
                             accel_m_s2=-omega**2*dz, fx=fx, fy=fy, fz=fz,
                             cover=d["covered_sites"], expose=d["uncovered_sites"],
                             solid=d["solid_sites"], links=d["links"], fallback=d["fallback_links"],
                             raw_mass_kg=d["wall_mass_error"], wall_work_J=d["ib_body_work"],
                             transport_z_Ns=d["wall_transport_impulse"][2]))
        yield rows


def cycle_summary(rows):
    fz = np.array([r["fz"] for r in rows])
    return dict(cycle=rows[-1]["cycle"], steps=len(rows), fx_mean=np.mean([r["fx"] for r in rows]),
                fz_mean=np.mean(fz), fz_rms=np.std(fz), **harmonics(fz),
                work_J=sum(r["wall_work_J"] for r in rows),
                covers=sum(r["cover"] for r in rows), exposures=sum(r["expose"] for r in rows),
                max_cover=max(r["cover"] for r in rows), max_expose=max(r["expose"] for r in rows),
                max_raw_mass_kg=max(abs(r["raw_mass_kg"]) for r in rows),
                max_fallback=max(r["fallback"] for r in rows))


def cylinder_fit(rows):
    v = np.array([r["speed_m_s"] for r in rows])
    a = np.array([r["accel_m_s2"] for r in rows])
    f = np.array([r["fz"] for r in rows])
    design = np.column_stack((-.5*v*abs(v), -.25*np.pi*a))
    coefficients = np.linalg.lstsq(design, f, rcond=None)[0]
    cd, ca = coefficients
    residual = f-design@coefficients
    return dict(cd=cd, ca=ca,
                cd_rel=cd/CYLINDER_REFERENCE[0]-1., ca_rel=ca/CYLINDER_REFERENCE[1]-1.,
                fit_rms=math.sqrt(np.mean(residual**2)))


def cylinder(cells, *, cycles=5, threads=1):
    """Oscillating cylinder in still fluid. D=U=rho=1, Re=100, KC=5, Ma about .05."""
    dx = 1./cells
    period = round(100.*math.sqrt(3.)*cells)
    dt = 5./period
    p, tri = ring(.5, dx, 12*cells)
    ref = dx  # rho U^2 D times span
    with Flow((25*cells+1, 1, 20*cells), dx, dt, 1., .01, boundary="radiation",
              origin=(-10., 0., -10.+.5*dx), cs=0., collision="recursive", threads=threads) as flow:
        for rows in cyclic_motion(flow, p, tri, section=True, amplitude=5./(2.*np.pi),
                                  period=period, cycles=cycles, reference=ref):
            yield flow.config, dict(cells=cells, **cycle_summary(rows), **cylinder_fit(rows)), rows


def airfoil(x, t, degrees):
    """Scaled NACA 0012 from the NASA Turbulence Modeling Resource, see SURFACE.md."""
    z = .594689181*(.298222773*np.sqrt(x) +
                    x*(-.127125232 + x*(-.357907906 + x*(.291984971 - .105174606*x))))*t
    alpha = np.deg2rad(degrees)
    X = .08*(.25+(x-.25)*np.cos(alpha)+z*np.sin(alpha))
    Z = .08*(z*np.cos(alpha)-(x-.25)*np.sin(alpha))
    return X, Z


def transverse(steps=8000):
    """Seed spanwise velocity on the homogeneous plane to test short-wave growth."""
    dx = .005
    dt = dx*.06/7.5
    stations = .0005+.9965*.5*(1.-np.cos(np.pi*np.linspace(0., 1., 65)))
    x = np.r_[stations[::-1], stations]
    sides = np.repeat([1., -1.], len(stations))
    X, Z = airfoil(x, sides, 14.)
    p, tri = ring(1., dx, len(x))
    p[:, 0], p[:, 2] = np.tile(X, 2), np.tile(Z, 2)
    rows = []
    with Flow((145, 1, 80), dx, dt, 1.2, 1.5e-5, velocity=(7.5, 0., 0.),
              origin=(-.24, 0., -.2+.5*dx), boundary="radiation", collision="recursive",
              cs=.16, ramp_steps=800, gust_amplitude=.3, gust_frequency=37.5) as flow:
        u = np.zeros(flow.shape+(3,))
        u[..., 1] = np.random.default_rng(3942).normal(size=flow.shape)*1.e-6
        flow.initialize(u)
        flow.set_surface(p, tri, periodic_y=True)
        v = np.zeros_like(p)
        for j in range(steps+1):
            if j:
                flow.trial_surface(p, v)
                flow.commit()
            if j % 400 == 0 or j == steps:
                u = flow.fields()["velocity"]
                rows.append(dict(step=j, peak_transverse_m_s=np.max(abs(u[..., 1])),
                                 peak_speed_m_s=np.linalg.norm(u, axis=-1).max(),
                                 force_y_N=flow.diagnostics()["force"][1]))
    return rows


def wing():
    """Capped, clipped NACA 0012, 80 mm chord, 160 mm span, 5 degrees incidence."""
    s = np.linspace(0., 1., 13)
    xc = .0005 + .9965*(.5*(1.-np.cos(np.pi*s)))
    x, y, t = np.meshgrid(xc, np.linspace(0., .16, 21), np.linspace(-1., 1., 7), indexing="ij")
    X, Z = airfoil(x, t, 5.)
    points = np.column_stack((X.ravel(), y.ravel(), Z.ravel()))
    ids = np.arange(x.size).reshape(x.shape)
    triangles = []
    for axis in range(3):
        for end in (0, 1):
            panel = np.take(ids, -end, axis=axis)
            quad = np.stack([panel[:-1, :-1], panel[1:, :-1], panel[1:, 1:], panel[:-1, 1:]],
                            axis=-1).reshape(-1, 4)
            if end == axis % 2:
                quad = quad[:, [0, 3, 2, 1]]
            triangles.append(quad[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3))
    skin = np.vstack(triangles)
    used = np.unique(skin)
    return points[used], np.searchsorted(used, skin)


def heave(*, moving_air, threads=1):
    """Prescribed finite-wing heave. Both runs use the same force scale."""
    dx = .005
    dt = dx*.06/7.5
    reference = .5*1.2*7.5**2*.08*.16
    velocity = (7.5 if moving_air else 0., 0., 0.)
    p, tri = wing()
    with Flow((97, 64, 48), dx, dt, 1.2, 1.5e-5, boundary="radiation", velocity=velocity,
              origin=(-24*dx, -15.5*dx, -23.5*dx), cs=.16, collision="recursive",
              threads=threads, ramp_steps=800 if moving_air else 0) as flow:
        for rows in cyclic_motion(flow, p, tri, section=False, amplitude=.65*dx, period=666,
                                  cycles=4 if moving_air else 3, reference=reference):
            yield flow.config, dict(speed=velocity[0], **cycle_summary(rows)), rows


def table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def record(path, cases):
    """Publish one summary per period, plus the raw last period for a separate audit."""
    path.mkdir(parents=True, exist_ok=False)
    summary = []
    for config, result, rows in cases:
        summary.append(result)
        print(path.name, "cycle", result["cycle"], "peak jump", result["peak_jump"],
              "high RMS", result["high_rms"], flush=True)
    table(path/"summary.csv", summary)
    table(path/"last_cycle.csv", rows)
    (path/"flow.json").write_text(json.dumps(asdict(config), indent=2, allow_nan=False)+"\n")


def benchmark(path):
    path.mkdir(parents=True, exist_ok=False)
    table(path/"couette.csv", [couette(n) for n in (4, 8, 16)])
    cases = [(np.zeros(3), 1., False), ((.01, .005, .015), 1., False),
             ((.01, .005, .015), 1.015, False), ((.03, .01, -.03), 1., True)]
    table(path/"motion_budget.csv", [periodic_budget(v, ratio=r, disturbed=d)
                                     for v, r, d in cases])


def read_case(folder, expected_cycles):
    def rows(name):
        with (folder/name).open(newline="") as stream:
            return [{k: json.loads(v) for k, v in row.items()} for row in csv.DictReader(stream)]

    config = json.loads((folder/"flow.json").read_text())
    summary = rows("summary.csv")
    trace = rows("last_cycle.csv")
    if (len(summary) != expected_cycles or not trace or config["collision"] != "recursive"
            or config["boundary"] != "radiation"
            or [r["cycle"] for r in summary] != list(range(1, expected_cycles+1))
            or any(r["step"] != (expected_cycles-1)*len(trace)+k
                   or r["phase"] != k/len(trace) for k, r in enumerate(trace, start=1))):
        raise ValueError(f"incomplete or inconsistent case at {folder}")
    measurements = cycle_summary(trace)
    if "cells" in summary[-1]:
        n = summary[-1]["cells"]
        if (config["shape"] != [25*n+1, 1, 20*n] or config["dx"] != 1./n
                or config["dt"] != 5./len(trace) or config["cs"] != 0.):
            raise ValueError(f"unexpected cylinder grid at {folder}")
        measurements.update(cylinder_fit(trace))
    for key, value in measurements.items():
        if not math.isclose(summary[-1][key], value, rel_tol=1.e-10, abs_tol=1.e-13):
            raise ValueError(f"inconsistent {key} in {folder}")
    return summary, trace, config


def report(root, control):
    """Read fresh case files and recompute last-period statistics before plotting."""
    from shutil import copyfile
    from validation_report import BLUE, INK, MUTED, ORANGE, TEAL, plt, save

    analytic = root/"analytic"
    shear = np.genfromtxt(analytic/"couette.csv", names=True, delimiter=",")
    counts = (8, 12, 16, 24, 32)
    wake = [read_case(root/f"cylinder{n}", 5) for n in counts]
    foils = [read_case(root/"still", 3), read_case(root/"heave", 4)]
    if [s[-1]["cells"] for s, _, _ in wake] != list(counts):
        raise ValueError("unexpected grid in cylinder sweep")
    if [cfg["velocity"][0] for _, _, cfg in foils] != [0., 7.5]:
        raise ValueError("unexpected heave speed")
    out = root/("report_control" if control is not None else "report")
    out.mkdir(exist_ok=False)
    for csv_name in ("couette.csv", "motion_budget.csv"):
        copyfile(analytic/csv_name, out/csv_name)
    copyfile(root/"transverse"/"growth.csv", out/"transverse.csv")
    table(out/"oscillating.csv", [row for summary, _, _ in wake for row in summary])
    table(out/"heave.csv", [row for summary, _, _ in foils for row in summary])
    # No decimation. Keep all samples needed to repeat the fits and load jumps.
    table(out/"oscillating_last.csv", [
        dict(cells=summary[-1]["cells"], phase=r["phase"], fz=r["fz"],
             cover=r["cover"], expose=r["expose"]) for summary, trace, _ in wake for r in trace])
    table(out/"heave_last.csv", [
        dict(speed=summary[-1]["speed"], phase=r["phase"], fx=r["fx"], fz=r["fz"],
             cover=r["cover"], expose=r["expose"], solid=r["solid"], links=r["links"],
             work_J=r["wall_work_J"]) for summary, trace, _ in foils for r in trace])

    if control is not None:
        copyfile(control/"transverse"/"growth.csv", out/"spatial_only.csv")
        results = []
        for name, chosen in (("cylinder12", wake[1]), ("still", foils[0]), ("heave", foils[1])):
            legacy = read_case(control/name, len(chosen[0]))
            if legacy[-1] != chosen[-1]:
                raise ValueError(f"motion control has a different configuration in {name}")
            for method, (summary, _, _) in (("control", legacy), ("symmetric", chosen)):
                s = summary[-1]
                results.append(dict(case=name, method=method, cycle=s["cycle"],
                                    peak_jump=s["peak_jump"], high_rms=s["high_rms"],
                                    fundamental=s["fundamental"], work_J=s["work_J"],
                                    cd=s.get("cd", ""), ca=s.get("ca", "")))
        table(out/"transition.csv", results)

    fig, axes = plt.subplots(2, 2, figsize=(11., 6.4), layout="constrained")
    convergence, fit, trace, spikes = axes.flat
    n = shear["cells"]
    convergence.loglog(n, shear["velocity_l2"]*100., "o-", color=TEAL, label="Velocity, L2")
    convergence.loglog(n, abs(shear["torque_relative"])*100., "s-", color=BLUE, label="Torque")
    convergence.loglog(n, 1.6*(n[0]/n)**2, "--", color=MUTED, label="Second order")
    convergence.set_xticks(n, labels=[str(int(x)) for x in n])
    convergence.minorticks_off()
    convergence.set(title="Circular Couette flow", xlabel="Intervals across gap", ylabel="Error (%)")
    convergence.legend(fontsize=9)
    last = [summary[-1] for summary, _, _ in wake]
    fit.axhline(0., color=MUTED, lw=1.)
    for key, label, color, marker in (("cd_rel", "Drag", ORANGE, "o"),
                                      ("ca_rel", "Added mass", BLUE, "s")):
        fit.plot(counts, [100.*s[key] for s in last], marker=marker, color=color, label=label)
    fit.set(title="Oscillating cylinder, Re = 100, KC = 5",
            xlabel="Intervals per diameter", ylabel="Difference from reference (%)", xticks=counts)
    fit.legend(fontsize=9)
    for j, color, width in ((0, ORANGE, .75), (-1, TEAL, 1.25)):
        data = wake[j][1]
        phase = [r["phase"] for r in data]
        trace.plot(phase, [r["fz"] for r in data], lw=width, color=color,
                   label=f"{counts[j]} per diameter")
    t = np.arange(501)/500.
    v, a = np.sin(2*np.pi*t), (2*np.pi/5)*np.cos(2*np.pi*t)
    cd, ca = CYLINDER_REFERENCE
    trace.plot(t, -.5*cd*v*abs(v)-.25*np.pi*ca*a, "--", lw=1.2, color=INK, label="Reference fit")
    ymin, ymax = trace.get_ylim()
    trace.set(title="Unfiltered in-line cylinder force", xlabel="Cycle 5, elapsed fraction",
              ylabel=r"$F_z/(\rho U^2 D h)$", xlim=(0., 1.), ylim=(ymin, 1.24*ymax))
    trace.legend(ncol=3, loc="upper center", fontsize=8)
    for key, label, color in (("peak_jump", "Largest one-step jump", ORANGE),
                              ("high_rms", "RMS above 10th harmonic", BLUE)):
        spikes.plot(counts, [s[key] for s in last], "o-", label=label, color=color)
    spikes.set(title="Force variation within the fifth cycle", xlabel="Intervals per diameter",
               ylabel="Dimensionless force", xticks=counts, ylim=(0., None))
    spikes.legend(fontsize=9)
    for ax in axes.flat:
        ax.grid(axis="y", alpha=.22)
        ax.set_axisbelow(True)
    save(fig, out/"loads.svg")

    fig, axes = plt.subplots(2, 2, figsize=(11., 6.1), layout="constrained", sharex=True,
                             sharey="row")
    for col, (summary, data, _) in enumerate(foils):
        top, lower = axes[:, col]
        phase = np.array([r["phase"] for r in data])
        fz = np.array([r["fz"] for r in data])
        changes = np.array([r["cover"]+r["expose"] for r in data])
        title = "Still fluid" if col == 0 else "7.5 m/s inflow"
        top.set(title=f"{title}, cycle {len(summary)}", ylabel="Lift / reference force")
        top.plot(phase, fz, lw=1.2, color=TEAL)
        lower.plot(phase[1:], np.diff(fz), color=BLUE, lw=1., label="One-step change")
        hit = changes[1:] > 0
        lower.scatter(phase[1:][hit], np.diff(fz)[hit], color=ORANGE, lw=0., zorder=5,
                      s=10.+changes[1:][hit]*.22, label="Cells enter or leave solid")
        lower.set(xlabel="Elapsed fraction of cycle", ylabel="Change / reference force",
                  xlim=(0., 1.))
        lower.legend(fontsize=8, loc="upper center", ncol=2)
        for ax in (top, lower):
            ax.grid(axis="y", alpha=.22)
            ax.set_axisbelow(True)
    ymin, ymax = axes[1, 0].get_ylim()
    axes[1, 0].set_ylim(ymin, 1.32*ymax)
    save(fig, out/"heave.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=("analytic", "transverse", "cylinder", "still", "heave", "report"))
    parser.add_argument("--cells", type=int, default=12, help="lattice intervals per cylinder diameter")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True, help="common study directory")
    parser.add_argument("--control", type=Path, help="old transition control directory for report")
    args = parser.parse_args()
    if args.case == "report":
        report(args.out, args.control)
    elif args.case == "analytic":
        benchmark(args.out/"analytic")
    elif args.case == "transverse":
        path = args.out/"transverse"
        path.mkdir(parents=True, exist_ok=False)
        table(path/"growth.csv", transverse())
    elif args.case == "cylinder":
        if args.cells < 6:
            parser.error("use at least 6 cells per diameter")
        record(args.out/f"cylinder{args.cells}", cylinder(args.cells, threads=args.threads))
    else:
        record(args.out/args.case, heave(moving_air=args.case == "heave", threads=args.threads))


if __name__ == "__main__":
    main()
