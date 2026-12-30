"""Closed-wall checks for interior mode. No Terra dependency."""
import argparse
import json
import math
from pathlib import Path
import time

import numpy as np

from astra_les import Flow
from surface_study import box, periodic_budget

# First positive zero of J_1. Check by direct summation on [0, alpha].
ALPHA = 3.8317059702075125


def bessel(order, x):
    """Power series, used only for the first radial mode."""
    y = np.asarray(x, dtype=float)/2.
    term = y**order/math.factorial(order)
    total = term.copy()
    for k in range(1, 22):
        term = term*(-y*y/(k*(k+order)))
        total = total + term
    return total


def cylinder(r, h, ns):
    angles = np.arange(ns)*(2.*math.pi/ns)
    ring = r*np.column_stack([np.cos(angles), np.sin(angles), np.zeros(ns)])
    p = np.vstack((ring, ring+[0., 0., h], [0., 0., 0.], [0., 0., h]))
    faces = []
    for i in range(ns):
        j = (i+1) % ns
        faces.extend([(i, j, ns+j), (i, ns+j, ns+i),
                      (2*ns, j, i), (2*ns+1, ns+i, ns+j)])
    return p, np.array(faces)


def whirl(n, *, speed=0.0002, threads=1):
    """Linear azimuthal Stokes eigenmode in a capped circular cylinder.

    Compare spatial decay and the torque on a stationary container. The
    nonzero centrifugal term in the simulation is second order in amplitude.
    """
    r, h, rho, nu = .02, .04, 1000., 1.e-4
    dx = r/n
    dt = .08*dx**2/nu
    rate = nu*((ALPHA/r)**2+(np.pi/h)**2)
    count = math.ceil(2./(dt*rate))
    shape = (2*n+8,)*3
    origin = (-r-3.5*dx, -r-3.5*dx, -3.5*dx)
    p, faces = cylinder(r, h, 8*n)
    x, y, z = np.indices(shape, dtype=float)*dx+np.array(origin)[:, None, None, None]
    radius = np.hypot(x, y)
    u = np.zeros(shape+(3,))
    domain = (radius < r) & (z > 0.) & (z < h)
    w = speed*bessel(1, ALPHA*radius[domain]/r)*np.sin(np.pi*z[domain]/h)/radius[domain]
    u[domain, 0] = -w*y[domain]
    u[domain, 1] = w*x[domain]
    continuum = 4.*rho*speed*h*r**3*bessel(2, ALPHA)/ALPHA
    with Flow(shape, dx, dt, rho, nu, boundary="periodic", collision="recursive",
              origin=origin, cs=0., threads=threads) as flow:
        flow.initialize(u)
        flow.set_surface(p, faces, interior=True)
        mask = ~flow.solid_mask()
        if (mask & ~domain).any():
            raise ValueError("lattice contains sites outside the exact cylinder")
        initial = u[mask]
        norm = np.sum(initial**2)
        fields = flow.fields()
        peak_mass = abs(float(np.sum(fields["density"][mask]-rho)*dx**3))
        torque_sum = peak_defect = max_force = 0.
        rows = []
        zero = np.zeros_like(p)
        stride = max(count//80, 1)
        for step in range(count+1):
            if step:
                force = flow.trial_surface(p, zero)
                flow.commit()
                torque = np.sum(p[:, 0]*force[:, 1]-p[:, 1]*force[:, 0])
                torque_sum += dt*torque
                max_force = max(max_force, np.linalg.norm(force.sum(axis=0)))
            if step % stride and step != count:
                continue
            fields = flow.fields()
            d, v = fields["density"][mask], fields["velocity"][mask]
            angular = dx**3*np.sum(d*(x[mask]*v[:, 1]-y[mask]*v[:, 0]))
            if not step:
                start = angular
            err = angular+torque_sum-start
            peak_defect = max(peak_defect, abs(err/start))
            peak_mass = max(peak_mass, abs(float(np.sum(d-rho)*dx**3)))
            t = step*dt
            factor = np.exp(-rate*t)
            velocity = np.sum(v*initial)/norm
            relative = np.sqrt(np.sum((v-initial*factor)**2)/norm)/factor
            rows.append([t, factor, velocity, angular/start, torque_sum/start, relative])
        obs = np.asarray(rows)
        keep = obs[:, 0]*rate >= .5
        fitted = -np.polyfit(obs[keep, 0], np.log(obs[keep, 2]), 1)[0]
        target = 1.-np.exp(-rate*count*dt)
        return dict(radial_cells=n, shape=shape, sides=8*n, time_step_s=dt, steps=count,
                    active_sites=int(mask.sum()), speed_m_s=speed, reference_1_s=rate,
                    measured_1_s=fitted, relative_rate_error=fitted/rate-1.,
                    final_relative_velocity_error=rows[-1][-1],
                    initial_angular_momentum_kgm2_s=start,
                    initial_quadrature_bias=start/continuum-1.,
                    torque_impulse_relative_error=torque_sum/(target*continuum)-1.,
                    sampled_angular_balance=peak_defect, peak_net_force_N=max_force,
                    sampled_mass_error_kg=peak_mass,
                    columns=["s", "exact_decay", "projected_decay", "angular_fraction",
                             "torque_impulse_fraction", "relative_velocity_error"],
                    trace=rows)


def compress(n=8, strain=.001, rule="volume"):
    """Small uniform shrinkage of a sealed cube, then relaxation at fixed volume."""
    dx, dt, rho, nu = 1./n, .08/n**2, 1., 1.
    shape = (n+8,)*3
    initial, triangles = box([-.5]*3, [.5]*3)
    with Flow(shape, dx, dt, rho, nu, origin=(-.5-3.5*dx,)*3, boundary="periodic",
              collision="recursive", cs=0.) as flow:
        flow.set_surface(initial, triangles, interior=True, interior_mass=rule)
        duration = 25*n
        p = initial.copy()
        max_mass = 0.
        work = 0.
        for i in range(1, duration+6*n*n+1):
            amplitude = .5*(1.-np.cos(np.pi*min(1., i/duration)))
            new = initial*(1.-strain*amplitude)
            force = flow.trial_surface(new, (new-p)/dt)
            flow.commit()
            work += np.sum(force*(new-p))
            p = new
            if i % n == 0:
                mask = ~flow.solid_mask()
                state = flow.diagnostics()
                base = state["surface_reference_density"]
                d = flow.fields()["density"][mask]
                mass = (state["fluid_volume"]*d.mean() if rule == "volume" else
                        base*state["fluid_volume"] + dx**3*np.sum(d-base))
                max_mass = max(max_mass, abs(mass-rho))
        mask = ~flow.solid_mask()
        pressure = flow.fields()["pressure"][mask]
        bulk = rho*(dx/dt)**2/3.
        reference = bulk*((1.-strain)**-3-1.)
        normal = np.zeros_like(p)
        a, b, c = p[triangles].transpose(1, 0, 2)
        for idx in triangles.T:
            np.add.at(normal, idx, np.cross(b-a, c-a)/6.)
        exact = normal*pressure.mean()
        return dict(cells=n, rule=rule, linear_strain=strain, volume_m3=flow.diagnostics()["fluid_volume"],
                    sampled_mass_error_kg=max_mass, wall_work_J=work, bulk_Pa=bulk,
                    reference_Pa=reference, mean_Pa=pressure.mean(),
                    relative_pressure_error=pressure.mean()/reference-1.,
                    relative_pressure_std=pressure.std()/abs(pressure.mean()),
                    relative_traction_error=np.linalg.norm(force-exact)/np.linalg.norm(exact))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--levels", type=int, nargs="+", default=[6, 8, 12, 16, 24])
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    data = dict(translating=[
        periodic_budget((.015, .008, -.019), steps=80, ratio=1.01,
                        interior=True, disturbed=disturbed, collision=law)
        for law in ("regularized", "recursive") for disturbed in (False, True)
    ], compression=[compress(strain=v) for v in [.002, .001, .0005]],
        reference_control=[compress(strain=v, rule="reference") for v in [.002, .001, .0005]],
        whirl=[])
    for n in args.levels:
        start = time.perf_counter()
        row = whirl(n, threads=args.threads)
        print(n, row["steps"], f'{row["relative_rate_error"]:+.6g}',
              f'{row["final_relative_velocity_error"]:.6g}', f"{time.perf_counter()-start:.2f}s")
        data["whirl"].append(row)
    data["amplitude_control"] = whirl(8, speed=.0001, threads=args.threads)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
