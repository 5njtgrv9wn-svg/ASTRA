"""Analytical checks for a shear wave, immersed sheet and channel flow."""
import argparse
import csv
import json
import math
from pathlib import Path

import numpy as np

from astra_les import Flow


def shear_wave(n, collision="regularized"):
    """An oblique, transverse Fourier mode. Its self-advection vanishes identically."""
    if n < 8 or n % 4:
        raise ValueError("use a multiple of four sites, at least 8")
    nu, end = .02, .25
    mean = np.array([.03, .02, -.015])
    amplitude = .05*np.array([1., 1., 3.])/math.sqrt(11)
    k = 2*math.pi*np.array([1., 2., -1.])
    coord = np.ogrid[:n, :n, :n]
    phase = sum(q*ki/n for q, ki in zip(coord, k))
    steps = n*n//16
    exact = amplitude*np.sin(phase[..., None] - np.dot(mean, k)*end)*math.exp(-nu*np.dot(k, k)*end)
    with Flow((n, n, n), dx=1./n, dt=end/steps, rho=1., nu=nu,
              boundary="periodic", cs=0., collision=collision) as flow:
        flow.initialize(mean + amplitude*np.sin(phase[..., None]))
        for _ in range(steps):
            flow.trial()
            flow.commit()
        u = flow.fields()["velocity"] - mean
    return dict(cells=n, steps=steps, velocity_relative_l2=float(np.linalg.norm(u-exact)
                                                               / np.linalg.norm(exact)))


def sheet(n, periods=3, collision="regularized", *, marker_kernel="roma", offset=0.,
          cs=0., sgs="smagorinsky", cw=None, report_sgs=False, hrr=None, observe=None):
    """A plane moving tangentially in a periodic fluid slab of height 1 m.

    The exact Stokes solution obeys iω U = ν U'' with U(0)=U(1)=A. A single
    sheet has two wet faces, so fluid force per area is 2ρν U'(0) in x.
    """
    if n < 8 or periods < 2:
        raise ValueError("sheet requires at least eight points and two periods")
    amplitude, omega, rho, nu = .08, 2.*math.pi, 1.2, math.pi/36.
    dx = 1./n
    period = n*n
    dt = 1./period
    q = (1.+1.j)*math.sqrt(omega/(2*nu))
    z = ((np.arange(n)-offset) % n)*dx
    exact = amplitude*np.cosh(q*(z-.5))/np.cosh(.5*q)
    shear = -2*rho*nu*amplitude*q*np.tanh(.5*q)
    points = np.indices((4, 4, 1)).reshape(3, -1).T*dx
    points[:, 2] = offset*dx
    areas = np.full(len(points), dx**2)
    coordinates, wall = points.copy(), np.zeros_like(points)
    measured = np.zeros(n, dtype=complex)
    reaction = 0.j
    peak_slip = peak_sgs = 0.
    peak_step = peak_k = normal_strain = None
    with Flow((4, 4, n), dx, dt, rho, nu, boundary="periodic", cs=cs, sgs=sgs, cw=cw, ib_iterations=1,
              collision=collision, marker_kernel=marker_kernel, hrr=hrr) as flow:
        initial = np.zeros(flow.shape+(3,))
        initial[..., 0] = exact.real
        flow.initialize(initial)
        for step in range(1, periods*period+1):
            theta = omega*step*dt
            coordinates[:, 0] = points[:, 0] + (amplitude/omega)*math.sin(theta)
            wall[:, 0] = amplitude*math.cos(theta)
            force = flow.trial(coordinates, wall, areas)
            flow.commit()
            if observe is not None:
                observe(flow)
            peak_slip = max(peak_slip, flow.diagnostics()["slip_max"])
            if step > (periods-1)*period:
                factor = (2./period)*np.exp(-1.j*theta)
                field = flow.fields()
                measured += factor*field["velocity"][..., 0].mean(axis=(0, 1))
                if report_sgs and field["nu_sgs"].max() > peak_sgs:
                    # Record the final-field normal strain at the site of the
                    # peak collision viscosity as a weak-compressibility check.
                    eddy = field["nu_sgs"]
                    i, j, peak_k = map(int, np.unravel_index(eddy.argmax(), flow.shape))
                    peak_sgs, peak_step = float(eddy[i, j, peak_k]), step
                    w = field["velocity"][i, j, :, 2]
                    normal_strain = float((w[(peak_k+1) % n]-w[peak_k-1])/(2*dx))
                reaction += factor*force[:, 0].sum()/areas.sum()
    result = dict(cells=n, steps=periods*period,
                  velocity_relative_l2=float(np.linalg.norm(measured-exact)/np.linalg.norm(exact)),
                  force_relative_error=float(abs(reaction/shear-1)),
                  force_amplitude_pa=float(abs(reaction)), exact_amplitude_pa=float(abs(shear)),
                  phase_error_deg=float(np.angle(reaction/shear, deg=True)), slip_max_m_s=peak_slip)
    if report_sgs:
        result.update(final_period_max_sgs_ratio=peak_sgs/nu, peak_sgs_step=peak_step,
                      peak_sgs_plane=peak_k, normal_strain_at_peak_s_inv=normal_strain)
    return result


def channel(n, collision="regularized"):
    """Plane Poiseuille flow driven by an inlet profile and outlet pressure.

    H=1, L=2, Re=1. Use the central half of the channel to compare velocity
    and pressure slope against a fully developed incompressible flow. The run
    starts at rest so the solution must develop from the prescribed inlet.
    """
    if n < 8 or n % 2:
        raise ValueError("use an even number of z sites, at least 8")
    dx, dt = 1./n, 2./(n*n)
    speed, rho, nu = .05, 1.2, .05
    steps = 30*n*n
    eta = (np.arange(n)+.5)*dx
    reference_u = 6*speed*eta*(1.-eta)
    reference_slope = -12*rho*nu*speed
    middle = slice(n//2, 3*n//2+1)
    x = (np.arange(n+1)-n//2)*dx
    history = []
    with Flow((2*n+1, 1, n), dx, dt, rho, nu, origin=(0., 0., .5*dx),
              velocity=(speed, 0., 0.), boundary="channel", ramp_steps=n*n, cs=0.,
              collision=collision) as flow:
        for step in range(1, steps+1):
            flow.trial()
            flow.commit()
            if step % (steps//3):
                continue
            fields = flow.fields()
            error = fields["velocity"][middle, 0].copy()
            error[..., 0] -= reference_u
            pressure = fields["pressure"][middle, 0].mean(axis=1)
            slope = float(np.dot(x, pressure)/np.dot(x, x))
            norm = math.sqrt(len(error))*np.linalg.norm(reference_u)
            history.append((error, slope))
    # Keep the original 20 s measurement. At that point the coarsest pressure
    # still oscillates through the target. Verify settling over the last 20 s.
    (early, p20), (previous, p40), (error, slope) = history
    return dict(cells=n, steps=steps, velocity_relative_l2=float(np.linalg.norm(error)/norm),
                pressure_slope_pa_m=slope, exact_slope_pa_m=reference_slope,
                slope_relative_error=abs(slope/reference_slope-1.),
                velocity_error_at_20=float(np.linalg.norm(early)/norm), slope_at_20=p20,
                velocity_error_at_40=float(np.linalg.norm(previous)/norm), slope_at_40=p40,
                velocity_change_40_to_60=float(np.linalg.norm(error-previous)/norm),
                slope_change_40_to_60=abs((slope-p40)/reference_slope))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collision", choices=("regularized", "recursive"), default="regularized")
    parser.add_argument("--marker-sweep", action="store_true",
                        help="run only the planar sheet, varying kernel and normal offset")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    if args.marker_sweep:
        rows = [dict(collision=args.collision, marker_kernel=kernel, offset=offset,
                     **sheet(n, collision=args.collision, marker_kernel=kernel, offset=offset))
                for kernel in ("roma", "linear", "bao5") for offset in (0., .25, .5)
                for n in (12, 24, 48, 96)]
        with (args.out/"marker_sheet.csv").open("w", newline="") as dest:
            writer = csv.DictWriter(dest, rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        return
    for experiment, sizes in [(shear_wave, [16, 24, 32, 48]), (sheet, [12, 24, 48, 96]),
                              (channel, [12, 24, 48])]:
        rows = [experiment(n, collision=args.collision) for n in sizes]
        with (args.out/(experiment.__name__+".csv")).open("w", newline="") as dest:
            writer = csv.DictWriter(dest, rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(experiment.__name__, rows)
    (args.out/"summary.json").write_text(json.dumps(dict(config=dict(collision=args.collision)))+"\n")


if __name__ == "__main__":
    main()
