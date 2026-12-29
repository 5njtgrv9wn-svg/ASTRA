"""Independent linearized duct and oblique-sound controls without a grid transition.

There is no refinement interface in this calculation. It estimates how much
amplitude and phase error arises from the choice of *exterior* discretization.
Use the radiation setup for the empty duct and the periodic setup for sound.
Both calculations require perturbations that are small enough to linearize
the recursive closure about constant translation.
"""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from refinement_study import relative, table


def response(options, ratio):
    if (options["boundary"] != "radiation" or options["collision"] != "recursive"
            or ratio not in (1, 2)):
        raise ValueError("requires recursive radiation and one of the two grid levels")
    cells = options["shape"][0]-1
    if cells % ratio:
        raise ValueError("outlet must be collocated")
    n = cells//ratio+1
    h = options["dx"]*ratio
    dt = options["dt"]*ratio
    speed = options["velocity"][0]*dt/h
    omega = 2.*np.pi*options["gust_frequency"]
    z = np.exp(1j*omega*dt)
    tau = .5+3.*options["nu"]*dt/h**2
    keep = 1.-1./tau

    # Variables at each site are post-collision transverse momentum m and
    # mixed second moment H. The recursive closure gives q=E[cx² cz].
    m, h2 = np.eye(2)
    q = (1./3.-speed**2)*m + 2.*speed*h2
    towards_positive = .5*(q+h2)
    towards_negative = .5*(q-h2)
    A = np.zeros((2*n, 2*n), dtype=complex)
    r = np.zeros(2*n, dtype=complex)
    for i in range(1, n-1):
        j = 2*i
        A[j, j-2:j] = -towards_positive
        A[j, j:j+2] = (z-1.)*m + q
        A[j, j+2:j+4] = -towards_negative
        A[j+1, j-2:j] = -keep*towards_positive
        A[j+1, j:j+2] = z*(h2-speed*m/tau)
        A[j+1, j+2:j+4] = keep*towards_negative

    # Prescribe a unit inlet command and extrapolate the previous spatial
    # neighbor's nonequilibrium moment at the same time. The last plane
    # advects the transverse mode with a one-sided characteristic update.
    A[0, 0], r[0] = 1., 1.
    A[1, :2], A[1, 2:4] = h2-speed*m, speed*m-h2
    A[-2, -2], A[-2, -4] = z-1.+speed, -speed
    A[-1, -2:], A[-1, -4:-2] = h2-speed*m, speed*m-h2
    wave = np.linalg.solve(A, r)
    relative = np.linalg.norm(A@wave-r)/np.linalg.norm(r)
    if relative > 1.e-10:
        raise RuntimeError(f"linear solve relative residual {relative}")
    return wave[::2]


def compare(root):
    rows, sha = [], None
    for n in (16, 32, 64):
        report = json.loads((root/f"gust-radiation-{n}"/"summary.json").read_text())
        if sha is None:
            sha = report["sha256"]
        if sha != report["sha256"]:
            raise ValueError("mixed solver builds")
        data = report["results"]
        options = data["options"]
        h = options["dx"]
        U = options["velocity"][0]
        omega = 2.*np.pi*options["gust_frequency"]
        fine = response(options, 1)
        outer = response(options, 2)
        lo, hi = data["fine_box"]
        for site, measured in zip(data["probes"], data["response"]):
            i = site[0]
            if i % 2:
                raise ValueError("choose coarse-coincident probes")
            interp = not lo[0]+2 <= i <= hi[0]-2
            factor = .5*(1.+np.cos(omega*options["dt"])) if interp else 1.
            fc = outer[i//2]*factor/fine[i]
            ideal = np.exp(-1j*omega*i*h/U)
            rows.append(dict(cells=n, chords=measured["chords"],
                             uniform_symbol_m_s=abs(fine[i])*options["gust_amplitude"],
                             uniform_observed_m_s=measured["uniform"]["amplitude_m_s"],
                             uniform_symbol_deg=np.angle(fine[i]/ideal, deg=True),
                             uniform_observed_deg=measured["uniform"]["phase_vs_advection_deg"],
                             outer_symbol_ratio=abs(fc), refined_ratio=1.+measured["amplitude_change"],
                             outer_symbol_deg=np.angle(fc, deg=True),
                             refined_deg=measured["phase_change_deg"]))
    return rows


def plane_wave(options, steps, ratio):
    """Evolve one complex D3Q19 Fourier mode in a spatially uniform medium.

    Linearize about rho=1. Acoustic scaling keeps h/dt=1. SGS stress is
    quadratic in the perturbation so it vanishes at first order. The trace
    relaxation in our all-coarse symbol is that of the exterior kernel.
    """
    if (options["boundary"] != "periodic" or options["collision"] != "recursive"
            or options["dt"] != options["dx"] or options["rho"] != 1.
            or ratio not in (1, 2) or steps % ratio):
        raise ValueError("unexpected periodic plane-wave parameters")
    h = options["dx"]*ratio
    v = np.asarray(options["velocity"])
    k = 2.*np.pi/(np.asarray(options["shape"])*options["dx"])
    e = np.array([a for a in product((-1., 0., 1.), repeat=3) if np.dot(a, a) < 3])
    s = np.sum(e*e, axis=1)
    w = np.choose(s.astype(int), (1./3, 1./18, 1./36))
    hermite = e[:, :, None]*e[:, None, :] - np.eye(3)/3.
    stream = np.exp(-1j*h*(e@k))
    shear = 1.-1./(.5+3.*options["nu"]/h)
    bulk = 1.-1./(.5+.5/ratio)
    # Linear perturbations in density, velocity and post-collision stress.
    dr, du = 1., k/(np.sqrt(3.)*np.linalg.norm(k))
    stress = np.zeros((3, 3))
    mixed = []
    for a, b in product(range(3), repeat=2):
        if a != b:
            # Basis for a change in the abb raw moment. It carries zero
            # density, momentum and second-order moment by construction.
            mixed.append((a, b, e[:, a]*(.25*e[:, b]**2-.5*(s == 1))))
    def advective(r, u):
        return np.outer(v, v)*r + np.outer(v, u) + np.outer(u, v)
    wave = []
    for _ in range(steps//ratio):
        second = advective(dr, du)+stress
        g = w*(dr + 3.*(e@(du+v*dr)) + 4.5*np.einsum("ijk,jk->i", hermite, second))
        for a, b, coeff in mixed:
            g = g + coeff*(du[a]*v[b]**2+v[a]*second[b, b]+2.*v[b]*stress[a, b])
        g = g*stream
        dr = np.sum(g)
        du = e.T@g-v*dr
        inst = np.einsum("ijk,i->jk", hermite, g)-advective(dr, du)
        iso = np.eye(3)*(np.trace(inst)/3.)
        stress = shear*(inst-iso)+bulk*iso
        wave.append(np.r_[dr, du])
    return np.asarray(wave), k


def acoustic(root):
    """Compare linear predictions to the independent uniform simulation.

    The all-coarse comparison includes trilinear resampling at odd sites.
    Averaging over the eight parity classes is exact for this single
    periodic mode, since each class contains a complete period.
    """
    rows, sha = [], None
    for n in (1, 2):
        folder = root/f"corner{n}"
        report = json.loads((folder/"summary.json").read_text())
        if sha is None:
            sha = report["sha256"]
        if sha != report["sha256"]:
            raise ValueError("mixed solver builds")
        data = report["results"]
        cfg, steps = data["options"], data["steps"]
        fine, k = plane_wave(cfg, steps, 1)
        coarse, _ = plane_wave(cfg, steps, 2)
        raw = np.loadtxt(folder/"corner.csv", skiprows=1, delimiter=",")
        phase = np.exp(1j*cfg["dx"]*(np.asarray(data["probes"])@k))
        pressure = np.imag(fine[:, :1]*phase)*1.e-4/3.
        factors = np.array([np.prod(np.cos(k*cfg["dx"]*p)) for p in product((0, 1), repeat=3)])
        a, b = fine[-1], coarse[-1]
        diff = factors[:, None]*b - a
        rows.append(dict(scale=n, uniform_probe_relative_l2=relative(pressure, raw[:, 1:4]),
                         exterior_only_relative_p=np.linalg.norm(diff[:, 0])/abs(a[0])/np.sqrt(8.),
                         exterior_only_relative_u=np.linalg.norm(diff[:, 1:])/np.linalg.norm(a[1:])/np.sqrt(8.),
                         exterior_only_phase_change_deg=np.angle(b[0]/a[0], deg=True),
                         refined_relative_p=data["relative_l2_pressure"],
                         refined_relative_u=data["relative_l2_velocity"]))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    root = parser.parse_args().out
    output = root/"report"
    output.mkdir(exist_ok=True)
    table(output/"gust_symbol.csv", compare(root))
    table(output/"sound_symbol.csv", acoustic(root))
