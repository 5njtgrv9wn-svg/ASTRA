"""Free, nonuniform acoustic oscillation in an immobile spherical cavity."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from astra_les import Flow

# First nonzero solution of tan(x)=x. This is a root of spherical j_1.
ROOT = 4.493409457909064


def sphere(radius, n):
    """Subdivide an octahedron, share vertices exactly and project onto a sphere."""
    vertices = []
    faces = []
    ids = {}

    def add(point):
        p = tuple(point)
        if p not in ids:
            ids[p] = len(vertices)
            vertices.append(point)
        return ids[p]

    for a in (1, -1):
        for b in (1, -1):
            for c in (1, -1):
                reverse = a*b*c < 0
                grid = {(i, j): add([a*i, b*j, c*(n-i-j)])
                        for i in range(n+1) for j in range(n-i+1)}
                for i in range(n):
                    for j in range(n-i):
                        first = [grid[i, j], grid[i+1, j], grid[i, j+1]]
                        faces.append(first[::-1] if reverse else first)
                        if i+j+1 < n:
                            second = [grid[i+1, j+1], grid[i, j+1], grid[i+1, j]]
                            faces.append(second[::-1] if reverse else second)
    v = np.asarray(vertices, dtype=float)
    return v * (radius/np.linalg.norm(v, axis=1))[:, None], np.asarray(faces)


def estimate(t, y):
    """Real second-order recurrence with a conjugate pair on uniform samples."""
    matrix = np.column_stack([y[1:-1], y[:-2], np.ones(len(y)-2)])
    a, b, _ = np.linalg.lstsq(matrix, y[2:], rcond=None)[0]
    pole = np.roots([1., -a, -b])[0]
    if not abs(pole.imag) > 0.:
        raise ValueError("no oscillatory pair")
    dt = t[1]-t[0]
    return abs(np.angle(pole))/(2.*np.pi*dt), math.log(abs(pole))/dt


def wave(n, *, threads=1, amplitude=10., cycles=4, bulk_tau=1.):
    # Linear, inviscid reference. Molecular viscosity and numerical
    # damping remain present in the lattice simulation.
    radius, rho, sound, nu = .02, 1.2, 343., 1.5e-5
    dx = radius/n
    dt = dx/(math.sqrt(3.)*sound)
    shape = (2*n+8,)*3
    origin = (-radius-3.5*dx,)*3
    vertices, faces = sphere(radius, n)
    freq = sound*ROOT/(2.*math.pi*radius)
    count = math.ceil(cycles/(dt*freq))
    radius_grid = np.sqrt(sum((i*dx+origin[0])**2 for i in np.indices(shape, dtype=float)))
    initial = amplitude * np.sinc(radius_grid*ROOT/(math.pi*radius))
    exact_wall = amplitude*math.sin(ROOT)/ROOT
    with Flow(shape, dx, dt, rho, nu, origin=origin, boundary="periodic",
              collision="recursive", cs=0., threads=threads) as gas:
        gas.initialize(np.zeros(shape+(3,)), rho+initial/sound**2)
        gas.set_surface(vertices, faces, interior=True, bulk_tau=bulk_tau)
        active = ~gas.solid_mask()
        volume = gas.diagnostics()["fluid_volume"]
        mode = initial[active]-initial[active].mean()
        norm = np.linalg.norm(mode)
        denominator = norm**2
        r = radius_grid[active] * ROOT / radius
        j1 = (np.sin(r)/r - np.cos(r))/r
        velocity_mode = (amplitude/(rho*sound))*j1
        velnorm = np.linalg.norm(velocity_mode)
        axis = np.column_stack([i*dx+origin[0] for i in np.nonzero(active)])
        axis /= radius_grid[active, None]
        v0 = velocity_mode[:, None] * axis
        zero = np.zeros_like(vertices)
        trace = []
        for step in range(1, count+1):
            force = gas.trial_surface(vertices, zero)
            gas.commit()
            data = gas.fields()
            p = data["pressure"][active]
            v = data["velocity"][active]
            modal = (p @ mode)/denominator
            radial = np.sum(v*v0)/velnorm**2
            orthogonal = np.linalg.norm(p-p.mean()-mode*modal)/norm
            # Uniform radial virtual dilation, dV/d(log R) = 3 V.
            traction = np.sum(force*vertices)/(3.*volume)
            trace.append([step*dt, modal, radial, traction/exact_wall, orthogonal, p.mean()])
    a = np.array(trace)
    t = a[:, 0]
    late = t*freq >= .25
    p_freq, rate = estimate(t[late], a[late, 1])
    u_freq, _ = estimate(t[late], a[late, 2])
    omega = 2.*np.pi*freq
    # Compare the entire time history with the inviscid solution. The force
    # is accumulated over the streaming interval and sampled at its midpoint.
    errors = a[:, 1:4] - np.column_stack([np.cos(t*omega), np.sin(t*omega),
                                          np.cos((t-.5*dt)*omega)])
    rms = np.sqrt(np.mean(errors**2, axis=0))
    return dict(cells_per_radius=n, bulk_tau=bulk_tau, triangles=len(faces), active_sites=int(active.sum()),
                volume_fraction=volume/(4.*np.pi*radius**3/3.), steps=count,
                amplitude_Pa=amplitude, frequency_Hz=freq, measured_pressure_Hz=p_freq,
                measured_velocity_Hz=u_freq, relative_pressure_frequency_error=p_freq/freq-1.,
                relative_velocity_frequency_error=u_freq/freq-1., rate_1_s=rate,
                measured_retention_per_cycle=math.exp(rate/freq),
                pressure_rms_over_peak=rms[0], velocity_rms_over_peak=rms[1],
                traction_rms_over_peak=rms[2], peak_shape_error=a[:, 4].max(),
                mean_pressure_range_Pa=np.ptp(a[:, 5]),
                columns=["time_s", "pressure_projection", "radial_velocity_projection",
                         "radial_force_projection", "pressure_shape_error", "mean_Pa"],
                trace=trace)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels", type=int, nargs="+", default=[6, 8, 12, 16, 24])
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    def sweep(tau):
        rows = []
        for n in args.levels:
            r = wave(n, threads=args.threads, bulk_tau=tau)
            print(tau, n, f"{r['measured_pressure_Hz']:.4f} Hz",
                  f"retained {r['measured_retention_per_cycle']:.4%}", flush=True)
            rows.append(r)
        return rows

    result = dict(levels=sweep(1.), lower_damping=sweep(.51),
                  amplitude_control=wave(12, threads=args.threads, amplitude=5.),
                  sensitivity=[wave(16, threads=args.threads, bulk_tau=t)
                               for t in (.75, .55, .5001)])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
