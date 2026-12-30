"""Cheap regression and continuum checks. The turbulence and wake studies are separate."""
import copy
import itertools
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from analytic import channel, shear_wave, sheet
from astra_les import Flow
from cylinder import analyze
from outlet_study import pulse, transient
from stability_study import E, REDUCE, empty_duct, jacobian, mode_measurement, shear_matrix


# Independent NumPy formulation with a generated velocity set, full stress tensors,
# equilibrium subtraction and periodic rolls. No use of the native direction order.
C = np.array([v for v in itertools.product((-1, 0, 1), repeat=3) if sum(map(abs, v)) < 3])
W = np.array([1./3, 1./18, 1./36])[np.abs(C).sum(axis=1)]
H = np.einsum("ki,kj->kij", C, C)-np.eye(3)/3


def equilibrium(r, u):
    cu = u @ C.T
    return W*r[..., None]*(1.+3*cu+4.5*cu**2-1.5*(u*u).sum(axis=-1, keepdims=True))


def recursive_populations(r, u, stress):
    """Set mixed third moments by solving a complete raw moment system.

    This uses neither the pair formulas nor the direction ordering in C++.
    Keep all raw moments of orders zero, one, two and four unchanged.
    """
    mixed = list(itertools.permutations(range(3), 2))
    powers = [np.ones(len(C)), *C.T]
    powers.extend(C[:, i]*C[:, j] for i, j in itertools.combinations_with_replacement(range(3), 2))
    powers.extend(C[:, i]*C[:, j]**2 for i, j in mixed)
    powers.extend(C[:, i]**2*C[:, j]**2 for i, j in itertools.combinations(range(3), 2))
    moments = np.asarray(powers)
    base = equilibrium(r, u)+4.5*W*np.einsum("...ij,qij->...q", stress, H)
    raw = base @ moments.T
    for k, (i, j) in enumerate(mixed, 10):
        raw[..., k] = (r*u[..., i]*(u[..., j]**2+1./3.)
                       + u[..., i]*stress[..., j, j]+2*u[..., j]*stress[..., i, j])
    return raw @ np.linalg.inv(moments).T


def reference_step(f, nu, cs, inlet, walls=False, recursive=False):
    incoming = np.stack([np.roll(f[..., k], c, (0, 1, 2)) for k, c in enumerate(C)], axis=-1)
    if walls:
        for k, c in enumerate(C):
            if not c[2]:
                continue
            z = 0 if c[2] > 0 else -1
            opposite = np.flatnonzero(np.all(C == -c, axis=1)).item()
            incoming[:, :, z, k] = f[:, :, z, opposite]
    r = incoming.sum(axis=-1)
    u = (incoming @ C)/r[..., None]
    eq = equilibrium(r, u)
    stress = np.einsum("...q,qi,qj->...ij", incoming-eq, C, C)
    stress -= np.trace(stress, axis1=-2, axis2=-1)[..., None, None]*np.eye(3)/3
    magnitude = np.sqrt(2*(stress**2).sum(axis=(-2, -1)))
    tau0 = 0.5+3*nu
    # A fixed point here also checks the quadratic formula in the C++ kernel.
    tau = tau0
    for _ in range(14):
        sgs = cs**2*magnitude*1.5/(r*tau)
        tau = tau0+3*sgs
    corr = np.einsum("...ij,qij->...q", stress, H)
    result = eq + 4.5*W*corr*(1.-1./tau[..., None])
    if recursive:
        post = stress*(1.-1./tau[..., None, None])
        result = recursive_populations(r, u, post)
    if inlet is not None:
        if recursive:
            result[0] = recursive_populations(r[1], inlet, post[1])
            result[-1] = recursive_populations(np.ones_like(r[-2]), u[-2], post[-2])
        else:
            result[0] = result[1]-eq[1]+equilibrium(r[1], inlet)
            result[-1] = result[-2]-eq[-2]+equilibrium(np.ones_like(r[-2]), u[-2])
        sgs[0] = sgs[1]
        sgs[-1] = sgs[-2]
    return result, sgs


def config(**changes):
    # Non-unit conversions detect swapped dx/dt, density or area factors.
    args = dict(shape=(11, 8, 9), dx=.06, dt=.003, rho=3.7, nu=.005,
                velocity=(.7, .03, -.02), origin=(-.3, -.1, .012), boundary="open")
    args.update(changes)
    return args


def markers(flow):
    x = np.array([[3.6, 2.8, 2.0], [4.2, 3.7, 2.1],
                  [4.4, 4.8, 3.6], [5.8, 4.2, 5.5]])*flow.dx + flow.origin
    u = np.array([[.2, 0., .1], [.3, -.03, .07], [.5, -.1, .1], [-.13, .01, .22]])
    a = np.array([.2, .8, .6, .9])*flow.dx**2
    return x, u, a


def reference_outlet(rho, u, mach):
    """Check the independent characteristic face step in lattice units.

    Write transverse upwind fluxes via a centered difference and a matrix
    viscosity. The 2 x 2 block in c log(rho) and the tangential speed v has
    flux Jacobian [[v,c],[c,v]] and absolute Jacobian [[c,v],[v,c]].
    """
    c = 1./math.sqrt(3.)
    r = rho[-1]
    length = len(rho)-1
    state = np.concatenate(((c*np.log(rho))[..., None], u), axis=-1)
    s = state[-1].copy()
    delta = state[-2]-state[-1]
    out = (s[..., 1]+c)*(delta[..., 0]+delta[..., 1])
    incoming = .25*(1.-mach*mach)*c*c*(r-1.)/(length*r)
    s[..., 2:] += np.maximum(s[..., 1:2], 0.)*delta[..., 2:]
    s[..., 0] += .5*(out-incoming)
    s[..., 1] += .5*(out+incoming)
    for _ in range(2):
        rhs = np.zeros_like(s)
        for axis in (0, 1):
            j = axis+2
            v = s[..., j:j+1]
            left, right = np.roll(s, 1, axis), np.roll(s, -1, axis)
            grad = .5*(right-left)
            lap = .5*(right+left)-s
            adv = -v*grad+abs(v)*lap
            adv[..., [0, j]] = (-v*grad[..., [0, j]] - c*grad[..., [j, 0]]
                                + c*lap[..., [0, j]] + v*lap[..., [j, 0]])
            rhs += adv
        plus = rhs[..., 1]+rhs[..., 0]
        minus = mach*(rhs[..., 1]-rhs[..., 0])
        rhs[..., 0] = .5*(plus-minus)
        rhs[..., 1] = .5*(plus+minus)
        s += .5*rhs
    return np.exp(s[..., 0]/c), s[..., 1:]


class FluidTests(unittest.TestCase):
    def test_free_stream(self):
        for boundary, collision in itertools.product(("open", "periodic", "radiation"),
                                                     ("regularized", "recursive")):
            with self.subTest(boundary=boundary, collision=collision), Flow(**config(
                    boundary=boundary, collision=collision)) as flow:
                for _ in range(20):
                    self.assertEqual(flow.trial().shape, (0, 3))
                    flow.commit()
                fields = flow.fields()
                self.assertLess(abs(fields["velocity"]-flow.config.velocity).max(), 2.e-12)
                self.assertLess(abs(fields["density"]-flow.rho).max(), 2.e-12)
                self.assertLess(abs(fields["pressure"]).max(), 1.e-10)
                self.assertLess(abs(fields["nu_sgs"]).max(), 1.e-13)

    def test_recursive_raw_moments(self):
        rng = np.random.default_rng(616)
        for boundary, cs in itertools.product(("open", "periodic", "channel", "radiation"), (0., .16)):
            velocity = (.7, 0., 0.) if boundary == "channel" else (.7, .03, -.02)
            with self.subTest(boundary=boundary, cs=cs), Flow(**config(
                    boundary=boundary, cs=cs, velocity=velocity, collision="recursive")) as flow:
                scale = flow.dx/flow.dt
                r = rng.uniform(.998, 1.002, flow.shape)
                u = rng.uniform(-.02, .02, flow.shape+(3,))
                f = recursive_populations(r, u, np.zeros(flow.shape+(3, 3)))
                flow.initialize(u*scale, r*flow.rho)
                inlet = np.array(velocity)/scale if boundary != "periodic" else None
                if boundary=="channel":
                    eta = (np.arange(flow.shape[2])+.5)/flow.shape[2]
                    inlet = 6*eta[:, None]*(1.-eta[:, None])*inlet
                for _ in range(4):
                    f, sgs = reference_step(f, flow.nu/(scale*flow.dx), cs, inlet,
                                            walls=boundary=="channel", recursive=True)
                    if boundary == "radiation":
                        rb, ub = reference_outlet(r, u, velocity[0]*math.sqrt(3.)/scale)
                        ri = f[-2].sum(axis=-1)
                        ui = (f[-2] @ C)/ri[..., None]
                        stress = np.einsum("...q,qi,qj->...ij", f[-2]-equilibrium(ri, ui), C, C)
                        f[-1] = recursive_populations(rb, ub, stress)
                    r = f.sum(axis=-1)
                    u = (f @ C)/r[..., None]
                    flow.trial()
                    flow.commit()
                    fields = flow.fields()
                    np.testing.assert_allclose(fields["velocity"], u*scale, atol=1.e-13, rtol=1.e-12)
                    np.testing.assert_allclose(fields["density"], r*flow.rho, atol=1.e-13, rtol=1.e-13)
                    np.testing.assert_allclose(fields["nu_sgs"], sgs*scale*flow.dx,
                                               atol=1.e-14, rtol=1.e-12)

    def test_recursive_immersed_stress_and_restart(self):
        # Predict independently. Check that the wall impulse changes velocity,
        # retains stress and re-centres all six mixed third raw moments.
        rng = np.random.default_rng(428)
        with TemporaryDirectory() as root, Flow(**config(
                boundary="periodic", collision="recursive")) as flow:
            scale = flow.dx/flow.dt
            r = rng.uniform(.999, 1.001, flow.shape)
            u = rng.uniform(-.025, .025, flow.shape+(3,))
            flow.initialize(u*scale, r*flow.rho)
            f = recursive_populations(r, u, np.zeros(flow.shape+(3, 3)))
            nu = flow.nu/(scale*flow.dx)
            f, _ = reference_step(f, nu, flow.config.cs, None, recursive=True)
            rp = f.sum(axis=-1)
            up = (f @ C)/rp[..., None]
            stress = np.einsum("...q,qi,qj->...ij", f-equilibrium(rp, up), C, C)
            x, v, area = markers(flow)
            force = flow.trial(x, v, area)
            flow.trial(x+.01, -v, area)
            np.testing.assert_array_equal(force, flow.trial(x, v, area))
            flow.commit()
            fields = flow.fields()
            np.testing.assert_allclose(fields["density"], rp*flow.rho, atol=1.e-13, rtol=1.e-13)
            new = fields["velocity"]/scale
            fluid = np.einsum("ijk,ijkl->l", rp, new-up)*(flow.dx**3*flow.rho*scale)
            np.testing.assert_allclose(fluid, -flow.dt*force.sum(axis=0), atol=5.e-15, rtol=1.e-12)
            f = recursive_populations(rp, new, stress)
            f, _ = reference_step(f, nu, flow.config.cs, None, recursive=True)
            path = Path(root)/"checkpoint"
            flow.save(path)
            with Flow.load(path, threads=2) as restarted:
                self.assertEqual(restarted.config.collision, "recursive")
                for run in (flow, restarted):
                    run.trial()
                    run.commit()
                np.testing.assert_array_equal(flow.fields()["velocity"], restarted.fields()["velocity"])
            np.testing.assert_allclose(flow.fields()["velocity"],
                                       scale*(f @ C)/f.sum(axis=-1, keepdims=True),
                                       atol=2.e-13, rtol=1.e-12)

    def test_short_wave_shear_growth(self):
        # The legacy projection has a growing short-wave shear branch at this
        # relaxation time. An exact periodic test distinguishes it from an echo.
        for collision in ("regularized", "recursive"):
            with self.subTest(collision=collision):
                row = mode_measurement(collision)
                self.assertLess(row["absolute_complex_error"], 1.e-8)
                if collision=="recursive":
                    self.assertLess(row["measured_gain"], .995)
                k = 2.*np.pi*row["order"]/row["sites"]
                speed, tau = row["speed"], row["tau"]
                matrix = jacobian((speed, 0., 0.), tau, collision)
                symbol = (REDUCE*np.exp(-1j*k*E[:, 0])) @ matrix
                indices = np.ix_([3, 7], [3, 7])
                # The 3-D map uses pre-collision moments. The two-variable
                # map uses post-collision ones. Compare at the same time level.
                post = np.array([[1., 0.], [speed/tau, 1.-1./tau]])
                axial = shear_matrix(k, speed, tau, collision)[0]
                np.testing.assert_allclose(post @ symbol[indices], axial @ post,
                                           atol=2.e-14, rtol=2.e-14)

    def test_recursive_empty_duct(self):
        row, _, _, _ = empty_duct(16, "recursive")
        self.assertAlmostEqual(row["amplitude_m_s"], .3, delta=.01)
        self.assertAlmostEqual(row["phase_deg"], -144., delta=2.)
        self.assertLess(row["rms_residual_m_s"], .0005)
        self.assertLess(row["pressure_std_pa"], .2)

    def test_checkpoint_before_collision_option(self):
        with self.assertRaises(ValueError):
            Flow(**config(collision="missing"))
        with TemporaryDirectory() as root, Flow(**config()) as flow:
            path = Path(root)/"compat.npz"
            flow.trial(*markers(flow))
            flow.commit()
            flow.save(path)
            with np.load(path, allow_pickle=False) as checkpoint:
                meta = json.loads(checkpoint["metadata"].item())
                state = checkpoint["state"]
            self.assertEqual(meta["config"].pop("collision"), "regularized")
            np.savez(path, metadata=json.dumps(meta), state=state)
            with Flow.load(path) as restored:
                self.assertEqual(restored.config, flow.config)
                np.testing.assert_array_equal(flow.trial(*markers(flow)), restored.trial(*markers(flow)))

    def test_radiation_spatial_terms(self):
        rng = np.random.default_rng(478)
        for ny in (1, 2, 7):
            with self.subTest(ny=ny), Flow(**config(
                    shape=(14, ny, 11), boundary="radiation", threads=2)) as flow:
                speed = flow.dx/flow.dt
                u = rng.uniform(-.012, .012, flow.shape+(3,))
                r = rng.uniform(.998, 1.002, flow.shape)
                flow.initialize(u*speed, r*flow.rho)
                mach = flow.config.velocity[0]*math.sqrt(3.)/speed
                for _ in range(6):
                    expected_r, expected_u = reference_outlet(r, u, mach)
                    flow.trial()
                    flow.commit()
                    f = flow.fields()
                    u, r = f["velocity"]/speed, f["density"]/flow.rho
                    np.testing.assert_allclose(u[-1], expected_u, rtol=1.e-12, atol=5.e-15)
                    np.testing.assert_allclose(r[-1], expected_r, rtol=4.e-15, atol=5.e-15)
                    np.testing.assert_array_equal(f["nu_sgs"][-1], f["nu_sgs"][-2])
                self.assertEqual(Flow.grid_bytes(flow.shape, "radiation")-Flow.grid_bytes(flow.shape),
                                 64*ny*11)

    def test_radiation_transaction_and_gust(self):
        with TemporaryDirectory() as directory, Flow(**config(
                boundary="radiation", ramp_steps=6, gust_amplitude=.05,
                gust_frequency=1./(.003*20), gust_cycles=1)) as flow:
            x, u, a = markers(flow)
            for _ in range(7):
                flow.trial(x, u, a)
                flow.commit()
            saved = flow.fields()
            force = flow.trial(x, u, a)
            path = Path(directory)/"radiation"
            flow.save(path)
            flow.trial(x+.01, u*.5, a)
            np.testing.assert_array_equal(force, flow.trial(x, u, a))
            flow.rollback()
            for key, data in saved.items():
                np.testing.assert_array_equal(flow.fields()[key], data)
            with Flow.load(path, threads=2) as replay:
                self.assertEqual(replay.config.boundary, "radiation")
                for _ in range(20):
                    np.testing.assert_array_equal(flow.trial(x, u, a), replay.trial(x, u, a))
                    flow.commit()
                    replay.commit()
                    np.testing.assert_allclose(flow.fields()["velocity"][0, 0, 0],
                                               flow.inlet_velocity, atol=1.e-13)
                self.assertEqual(flow.diagnostics()["gust_z"], 0.)
                for key, data in flow.fields().items():
                    np.testing.assert_array_equal(replay.fields()[key], data)

    def test_radiation_echo_and_mean_recovery(self):
        rows, _ = pulse(96, .05)
        pressure, radiation = rows
        self.assertGreater(pressure["echo_peak_ratio"], .4)
        self.assertLess(radiation["echo_peak_ratio"], .05)
        self.assertLess(radiation["echo_norm_ratio"], .1*pressure["echo_norm_ratio"])
        for ramp in (False, True):
            rows, _ = transient(32, .05, ramp)
            pressure, radiation = rows
            self.assertLess(radiation["late_rms_at_probe"], .1*pressure["late_rms_at_probe"])
            self.assertLess(radiation["final_max_density_error"], 1.e-5)
            self.assertLess(radiation["final_max_speed_error"], 1.e-5)

    def test_lattice_against_tensor_formula(self):
        rng = np.random.default_rng(637)
        for boundary, cs in itertools.product(("periodic", "open"), (0., .16)):
            with self.subTest(boundary=boundary, cs=cs), Flow(**config(
                    boundary=boundary, cs=cs, threads=2)) as flow:
                u = rng.uniform(-.015, .015, flow.shape+(3,))
                r = rng.uniform(.998, 1.002, flow.shape)
                scale = flow.dx/flow.dt
                flow.initialize(u*scale, r*flow.rho)
                f = equilibrium(r, u)
                inlet = np.array(flow.config.velocity)/scale if boundary == "open" else None
                for _ in range(3):
                    f, sgs = reference_step(f, flow.nu/(scale*flow.dx), cs, inlet)
                    flow.trial()
                    flow.commit()
                    fields = flow.fields()
                    density = f.sum(axis=-1)
                    np.testing.assert_allclose(fields["density"], flow.rho*density, atol=3e-14, rtol=1e-13)
                    np.testing.assert_allclose(fields["velocity"], scale*(f @ C)/density[..., None],
                                               atol=8e-14, rtol=3e-13)
                    np.testing.assert_allclose(fields["pressure"], (density-1)*flow.rho*scale**2/3,
                                               atol=2e-12, rtol=1e-12)
                    np.testing.assert_allclose(fields["nu_sgs"], sgs*scale*flow.dx,
                                               atol=3e-15, rtol=1e-12)
                    if cs:
                        self.assertGreater(fields["nu_sgs"].mean(), 1.e-6)
                    else:
                        self.assertEqual(np.max(np.abs(fields["nu_sgs"])), 0.)

    def test_ramp_gust_cutoff_and_restart(self):
        with TemporaryDirectory() as directory:
            path = Path(directory)/"restart.state"
            with Flow(**config(ramp_steps=4, gust_amplitude=.14,
                               gust_frequency=1./(.003*8), gust_cycles=1)) as flow:
                np.testing.assert_allclose(flow.fields()["velocity"], 0., atol=1.e-15)
                for step in range(1, 11):
                    ramp = .5*(1.-math.cos(math.pi*step/4)) if step<4 else 1.
                    gust = .14*math.sin(2*math.pi*step/8) if step<8 else 0.
                    expected = np.array([.7, .03, -.02+gust])*ramp
                    flow.trial()
                    np.testing.assert_allclose(flow.diagnostics()["inlet_velocity"], expected, atol=1.e-14)
                    self.assertEqual(flow.step, step-1)
                    flow.commit()
                    self.assertLess(np.abs(flow.fields()["velocity"][0]-expected).max(), 2.e-14)
                    if step == 3:
                        flow.save(path)
                with Flow.load(path) as replay:
                    while replay.step < flow.step:
                        replay.trial()
                        replay.commit()
                    np.testing.assert_array_equal(flow.fields()["velocity"], replay.fields()["velocity"])
                    self.assertEqual(replay.diagnostics()["gust_z"], 0.)

    def test_channel_reflections_and_profile(self):
        # A spatially varying field exercises diagonal links and the outlet
        # corners independently of the straight-channel solution.
        rng = np.random.default_rng(821)
        with Flow(**config(boundary="channel", velocity=(.7, 0., 0.), ramp_steps=3)) as flow:
            velocity = rng.uniform(-.01, .01, flow.shape+(3,))
            density = rng.uniform(.999, 1.001, flow.shape)
            scale = flow.dx/flow.dt
            flow.initialize(velocity*scale, density*flow.rho)
            f = equilibrium(density, velocity)
            eta = (np.arange(flow.shape[2])+.5)/flow.shape[2]
            for step in range(1, 5):
                mean = .7*(.5-.5*math.cos(math.pi*min(1., step/3)))
                inlet = np.zeros((flow.shape[2], 3))
                inlet[:, 0] = (6*mean/scale)*eta*(1.-eta)
                f, _ = reference_step(f, flow.nu/(scale*flow.dx), .16, inlet, walls=True)
                flow.trial()
                flow.commit()
                fields = flow.fields()
                r = f.sum(axis=-1)
                np.testing.assert_allclose(fields["velocity"], scale*(f @ C)/r[..., None],
                                           atol=8e-14, rtol=3e-13)
                np.testing.assert_allclose(fields["density"], flow.rho*r, atol=8e-14, rtol=3e-13)
                np.testing.assert_allclose(fields["pressure"][-1], 0., atol=2e-12)
                np.testing.assert_allclose(flow.inlet_velocity, (mean, 0., 0.), atol=1.e-14)

    def test_channel_guard_and_restart(self):
        for options in (dict(velocity=(.5, .1, 0.)), dict(velocity=(1.4, 0., 0.)),
                        dict(velocity=(.5, 0., 0.), gust_frequency=1., gust_amplitude=.2)):
            with self.assertRaises(ValueError):
                Flow(**config(boundary="channel", **options))
        with TemporaryDirectory() as directory, Flow(**config(
                boundary="channel", velocity=(.5, 0., 0.))) as flow:
            nz = flow.shape[2]
            eta = (np.arange(nz)+.5)/nz
            np.testing.assert_allclose(flow.fields()["velocity"][0, 0, :, 0],
                                       3.*eta*(1.-eta), atol=1.e-14)
            x, u, a = markers(flow)
            original = flow.trial(x, u, a)
            for z in (-1., .45, nz-1.45, nz+3.):
                bad = x.copy()
                bad[-1, 2] = flow.origin[2]+z*flow.dx
                with self.assertRaisesRegex(RuntimeError, "channel wall"):
                    flow.trial(bad, u, a)
                with self.assertRaises(RuntimeError):
                    flow.commit()
                np.testing.assert_array_equal(flow.trial(x, u, a), original)
            flow.commit()
            path = Path(directory)/"channel"
            flow.save(path)
            with Flow.load(path) as replay:
                self.assertEqual(replay.config.boundary, "channel")
                np.testing.assert_array_equal(flow.trial(x, u, a), replay.trial(x, u, a))

    def test_poiseuille_channel(self):
        coarse, fine = channel(12), channel(24)
        for row in (coarse, fine):
            self.assertLess(row["velocity_change_40_to_60"], 1.e-5)
            self.assertLess(row["slope_change_40_to_60"], 1.e-5)
        for key in ("velocity_relative_l2", "slope_relative_error"):
            self.assertLess(fine[key], .01)
            self.assertLess(fine[key], .65*coarse[key])

    def test_probes_read_only_committed_sites(self):
        with Flow(**config()) as flow:
            x, u, a = markers(flow)
            for _ in range(4):
                flow.trial(x, u, a)
                flow.commit()
            fields = flow.fields()
            # Non-contiguous input, both end planes and a repeated site.
            ijk = np.array([[0, 0, 0], [4, 3, 2], [10, 7, 8], [4, 3, 2]], dtype=np.int32)[::-1]
            flow.trial(x, -u, a)
            expected = {key: value[tuple(ijk.T)] for key, value in fields.items()}
            for ids in (ijk, ijk.tolist(), ijk.astype(np.uint64)):
                probes = flow.probes(ids)
                self.assertEqual(probes.keys(), fields.keys())
                for key, value in probes.items():
                    self.assertEqual(value.shape, expected[key].shape)
                    np.testing.assert_allclose(value, expected[key], rtol=1e-13, atol=2e-12)
            empty = flow.probes(np.empty((0, 3), dtype=int))
            self.assertEqual(empty["velocity"].shape, (0, 3))
            self.assertEqual(empty["pressure"].shape, (0,))
            flow.commit()
            self.assertFalse(np.array_equal(expected["velocity"], flow.probes(ijk)["velocity"]))

    def test_probe_bounds(self):
        with Flow(**config(boundary="periodic")) as flow:
            for bad in ([[0., 0., 0.]], [0, 0, 0], [[0, 0]], [[True, False, False]]):
                with self.assertRaises(ValueError):
                    flow.probes(bad)
            with self.assertRaises(IndexError):
                flow.probes(np.array([[2**64-1, 0, 0]], dtype=np.uint64))
            for axis, size in enumerate(flow.shape):
                for coordinate in (-1, size, 2**35):
                    bad = np.zeros((2, 3), dtype=int)
                    bad[1, axis] = coordinate
                    with self.assertRaises(IndexError):
                        flow.probes(bad)

    def test_impulse_torque_and_power(self):
        with Flow(**config(velocity=(0., 0., 0.), boundary="periodic")) as flow:
            x, wall, area = markers(flow)
            reaction = flow.trial(x, wall, area)
            flow.commit()
            fields = flow.fields()
            grid = np.moveaxis(np.indices(flow.shape), 0, -1)*flow.dx + flow.origin
            momentum = fields["density"][..., None]*fields["velocity"]*flow.dx**3
            np.testing.assert_allclose(momentum.sum(axis=(0, 1, 2)), -reaction.sum(axis=0)*flow.dt,
                                       rtol=1e-12, atol=2e-16)
            np.testing.assert_allclose(np.cross(grid, momentum).sum(axis=(0, 1, 2)),
                                       -np.cross(x, reaction).sum(axis=0)*flow.dt, atol=2.e-16)
            np.testing.assert_allclose(fields["density"], flow.rho, rtol=1e-14)
            d = flow.diagnostics()
            fluid_ke = .5*np.sum(momentum*fields["velocity"])
            self.assertAlmostEqual(d["ib_fluid_energy_change"], fluid_ke, delta=1.e-15)
            self.assertAlmostEqual(d["ib_body_work"], np.sum(wall*reaction)*flow.dt, delta=1.e-15)
            self.assertLess(d["ib_body_work"]+fluid_ke, 0.)
            self.assertLess(d["slip_rms"], d["slip_initial_rms"])

    def test_coincident_quadrature_split_and_periodicity(self):
        with Flow(**config(boundary="periodic")) as flow:
            x, u, a = markers(flow)
            expected = flow.trial(x, u, a)
            split = flow.trial(np.vstack((x, x)), np.vstack((u, u)), np.r_[.25*a, .75*a])
            np.testing.assert_allclose(split, np.vstack((.25*expected, .75*expected)), atol=1e-13)
            wrapped = flow.trial(x+flow.dx*np.array(flow.shape), u, a)
            np.testing.assert_allclose(wrapped, expected, atol=1e-13)

    def test_periodic_mass_and_momentum_over_moving_steps(self):
        with Flow(**config(boundary="periodic")) as flow:
            rng = np.random.default_rng(31)
            density = flow.rho*rng.uniform(.998, 1.002, flow.shape)
            velocity = rng.uniform(-.08, .08, flow.shape+(3,))
            flow.initialize(velocity, density)
            def momentum(r, v):
                return np.einsum("ijk,ijkl->l", r, v)*flow.dx**3

            initial = momentum(density, velocity)
            body_impulse = np.zeros(3)
            x, u, a = markers(flow)
            # Exercise a support crossing a periodic seam. A global unwrapped
            # angular momentum balance would also need the periodic flux.
            x[:, 2] += 6.5*flow.dx
            for _ in range(16):
                x = x+flow.dt*u
                flow.trial(x, -u, a)
                body_impulse += flow.dt*flow.trial(x, u, a).sum(axis=0)
                flow.commit()
                f = flow.fields()
                self.assertAlmostEqual(f["density"].sum()/density.sum(), 1., delta=8.e-14)
                balance = momentum(f["density"], f["velocity"])+body_impulse
                np.testing.assert_allclose(balance, initial, rtol=2.e-12, atol=5.e-15)

    def test_fixed_span_reduction(self):
        results = []
        for span in (1, 4):
            with Flow(**config(shape=(12, span, 10), velocity=(.7, 0., 0.))) as flow:
                x, u, a = markers(flow)
                x[:, 1] = flow.origin[1]+.6*flow.dx
                x = np.vstack([x + (0., i*flow.dx, 0.) for i in range(span)])
                for _ in range(8):
                    force = flow.trial(x, np.zeros_like(x), np.tile(a, span))
                    flow.commit()
                results.append((force.sum(axis=0)/span, flow.fields()["velocity"][:, 0]))
        for a, b in zip(*results):
            np.testing.assert_allclose(a, b, rtol=2.e-12, atol=1.e-13)

    def test_repeat_rollback_and_checkpoint(self):
        with Flow(**config()) as flow, TemporaryDirectory() as directory:
            x, u, a = markers(flow)
            for _ in range(4):
                flow.trial(x, u, a)
                flow.commit()
            initial = flow.fields()
            initial_info = flow.diagnostics()
            force = flow.trial(x, u, a)
            flow.trial(x+flow.dx*.25, u*1.6, a)
            flow.trial()
            np.testing.assert_array_equal(flow.trial(x, u, a), force)
            for name, value in flow.fields().items():
                np.testing.assert_array_equal(initial[name], value)
            path = Path(directory)/"state"
            flow.save(path)
            flow.rollback()
            self.assertEqual(flow.diagnostics(), initial_info)
            with self.assertRaises(RuntimeError):
                flow.commit()
            with Flow.load(path, threads=2) as replay:
                self.assertEqual(replay.diagnostics(), initial_info)
                self.assertEqual(flow.time, replay.time)
                for _ in range(5):
                    np.testing.assert_array_equal(flow.trial(x, u, a), replay.trial(x, u, a))
                    flow.commit()
                    replay.commit()
                for name, value in flow.fields().items():
                    np.testing.assert_array_equal(replay.fields()[name], value)

    def test_failed_trial_discards_candidate(self):
        with Flow(**config()) as flow:
            x, u, a = markers(flow)
            expected = flow.trial(x, u, a)
            bad = x.copy()
            bad[-1, 0] = flow.origin[0]
            for args in [(bad, u, a), (x, u, -a), (x, u*100, a),
                         (x, u, a*np.nan), (x, u[:2], a), (x, None, a), (x, u, a[:, None])]:
                with self.assertRaises((RuntimeError, ValueError)):
                    flow.trial(*args)
                with self.assertRaises(RuntimeError):
                    flow.commit()
                self.assertEqual(flow.step, 0)
                np.testing.assert_array_equal(flow.trial(x, u, a), expected)
            flow.commit()
            with self.assertRaises(RuntimeError):
                flow.initialize(np.zeros(flow.shape+(3,)))
            with self.assertRaises(RuntimeError):
                flow.commit()

    def test_configuration_and_lifetime(self):
        for bad in [dict(shape=(3, 8, 8)), dict(shape=(11, 0, 4)), dict(nu=0), dict(dt=-1),
                    dict(cs=float("nan")), dict(origin=(0., 0., np.inf)), dict(threads=0),
                    dict(ib_iterations=0), dict(velocity=(3., 0., 0.)), dict(boundary="wall"),
                    dict(gust_frequency=1., gust_amplitude=2.),
                    dict(gust_frequency=200., gust_amplitude=.2), dict(gust_amplitude=.2),
                    dict(boundary="periodic", ramp_steps=2), dict(gust_cycles=-1)]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                Flow(**config(**bad))
        with Flow(**config()) as flow:
            with self.assertRaises(TypeError):
                copy.copy(flow)
            with self.assertRaises(RuntimeError):
                flow.initialize(np.full(flow.shape+(3,), np.nan))
        flow.close()
        with self.assertRaises(RuntimeError):
            flow.trial()

    def test_oblique_wave_decay(self):
        coarse, fine = (shear_wave(n) for n in (16, 32))
        self.assertLess(fine["velocity_relative_l2"], .03)
        self.assertLess(fine["velocity_relative_l2"], .5*coarse["velocity_relative_l2"])

    def test_oscillating_sheet(self):
        # Four sites across the Stokes depth (n=24) leave >20% error even
        # with roundoff-level marker slip. The comparison needs refinement.
        coarse, middle, fine = (sheet(n) for n in (12, 24, 48))
        for row in (coarse, middle, fine):
            self.assertLess(row["slip_max_m_s"], 1e-10)
        for key in ("velocity_relative_l2", "force_relative_error"):
            self.assertLess(fine[key], .15)
            self.assertLess(middle[key], .7*coarse[key])
            self.assertLess(fine[key], .7*middle[key])

    def test_linear_interpolation_and_spreading(self):
        # Reference tensor-product hat evaluated at every fluid site. Use SI
        # velocities, density and area directly, including overlapping support.
        rng = np.random.default_rng(473)
        for collision in ("regularized", "recursive"):
            options = config(boundary="periodic", collision=collision, marker_kernel="linear")
            with Flow(**options) as flow:
                p, v, area = markers(flow)
                p[1] = p[0]+flow.dx*np.array([.15, .1, -.2])
                u = rng.uniform(-.05, .05, flow.shape+(3,))
                rho = flow.rho*rng.uniform(.999, 1.001, flow.shape)
                flow.initialize(u, rho)
                with Flow(**options) as free:
                    free.initialize(u, rho)
                    free.trial()
                    free.commit()
                    predictor = free.fields()
                grid = np.indices(flow.shape).reshape(3, -1).T*flow.dx+flow.origin
                r = predictor["density"].ravel()
                old = predictor["velocity"].reshape(-1, 3)
                distance = abs(p[:, None]-grid)/flow.dx
                J = np.prod(np.maximum(0., 1.-distance), axis=-1)
                np.testing.assert_allclose(J@grid, p, atol=1.e-15)
                scale = area/(J@((J.T@area)/r))
                expected = old.copy()
                F = np.zeros_like(p)
                for _ in range(flow.config.ib_iterations):
                    change = scale[:, None]*(v-J@expected)
                    F -= change*flow.dx**3/flow.dt
                    expected += (J.T@change)/r[:, None]
                force = flow.trial(p, v, area)
                np.testing.assert_allclose(force, F, rtol=1.e-12, atol=2.e-14)
                flow.commit()
                new = flow.fields()["velocity"].reshape(-1, 3)
                np.testing.assert_allclose(new, expected, rtol=1.e-12, atol=2.e-15)
                impulse = flow.dx**3*r[:, None]*(new-old)
                np.testing.assert_allclose(impulse.sum(axis=0), -force.sum(axis=0)*flow.dt, atol=1.e-15)
                np.testing.assert_allclose(np.cross(grid, impulse).sum(axis=0),
                                           -np.cross(p, force).sum(axis=0)*flow.dt, atol=1.e-15)
                self.assertAlmostEqual(flow.diagnostics()["ib_body_work"], flow.dt*np.sum(force*v))
                self.assertAlmostEqual(flow.diagnostics()["slip_max"],
                                       np.linalg.norm(v-J@new, axis=1).max())

    def test_plane_transfer_and_seam_crossing(self):
        for name in ("roma", "linear", "bao5"):
            with Flow((8, 1, 10), .125, .01, 2., .01, boundary="periodic",
                      marker_kernel=name, ib_iterations=1) as flow:
                p = np.zeros((8, 3))
                p[:, 0] = (np.arange(8)+.25)*flow.dx
                p[:, 1] = -.6*flow.dx
                v = np.zeros_like(p)
                v[:, 0] = .08
                area = np.full(8, flow.dx**2)
                for offset in (-.5, -.25, 0., .125, .25, .5, .875, 1.):
                    p[:, 2] = offset*flow.dx
                    s = offset % 1.
                    norm = {"roma": .5, "linear": s*s+(1.-s)**2, "bao5": .3925479281844402}[name]
                    reference = -flow.rho*flow.dx**3*v/(flow.dt*norm)
                    force = flow.trial(p, v, area)
                    np.testing.assert_allclose(force, reference, atol=1.e-14)
                    self.assertLess(flow.diagnostics()["slip_max"], 1.e-14)
                    if name == "linear":
                        self.assertEqual(flow.diagnostics()["sites"], 16 if s else 8)
                    shifted = p+flow.dx*np.array([-16., 1., 30.])
                    np.testing.assert_allclose(flow.trial(shifted, v, area), force, atol=1.e-14)
                flow.rollback()

    def test_bao5_marker_moments(self):
        # Recover the actual tensor-product stencil from the impulse on the
        # Eulerian grid. The expected moments do not use the solver weights.
        k = (38.-math.sqrt(69.))/60
        expected_norm = .3925479281844402
        targets = np.array([[.08, -.025, .0]])
        offsets = np.linspace(-.5, .5, 31)
        for i, r in enumerate(offsets):
            with Flow((10, 12, 9), .125, .01, 2., .01, boundary="periodic",
                      collision=("regularized", "recursive")[i % 2],
                      marker_kernel="bao5", ib_iterations=1) as flow:
                p = np.array([[5+r, 6+r*r, 4-r]])*flow.dx
                force = flow.trial(p, targets, np.array([flow.dx**2]))[0]
                np.testing.assert_allclose(force, -flow.rho*flow.dx**3*targets[0]/
                                           (flow.dt*expected_norm**3), rtol=1.e-13, atol=1.e-14)
                flow.commit()
                fields = flow.fields()
                impulse = fields["velocity"]*fields["density"][..., None]*flow.dx**3
                spread = impulse[..., 0]/(-flow.dt*force[0])
                self.assertGreaterEqual(spread.min(), -2.e-15)
                for axis, size in enumerate(flow.shape):
                    a = spread.sum(axis=tuple(d for d in range(3) if d != axis))
                    dx = np.arange(size)-p[0, axis]/flow.dx
                    for j, reference in enumerate([1., 0., k, 0.]):
                        self.assertAlmostEqual(a @ dx**j, reference, delta=1.e-12)
                    self.assertAlmostEqual(a @ a, expected_norm, delta=5.e-14)
                    self.assertLess(np.max(abs(a[abs(dx)>2.5]), initial=0.), 1.e-14)
                self.assertLess(flow.diagnostics()["slip_max"], 1.e-14)

    def test_grid_dependence_of_two_marker_interaction(self):
        # Cross term of J J^T for two kernel centers one site apart.
        # Collapse transverse directions by integrating actual fluid impulse.
        for rule, endpoints in (("linear", (0., .25)), ("roma", (2./9., .25)),
                                ("bao5", (.244574110198262, .246251817668305))):
            values = []
            for offset in np.linspace(0., .5, 65):
                with Flow((8, 1, 8), .125, .01, 2., .01, boundary="periodic",
                          marker_kernel=rule, ib_iterations=1) as f:
                    p = np.array([[3.+offset, 0., 4.]])*f.dx
                    force = f.trial(p, np.array([[.08, 0., 0.]]), np.array([f.dx**2]))
                    f.commit()
                    s = f.fields()
                    a = (s["density"]*s["velocity"][..., 0]).sum(axis=(1, 2))
                    a *= -f.dx**3/(f.dt*force[0, 0])
                    values.append(a @ np.roll(a, 1))
            np.testing.assert_allclose([min(values), max(values)], endpoints, rtol=0, atol=1.e-13)

    def test_bao5_guards_and_restart(self):
        with TemporaryDirectory() as d:
            path = Path(d)/"flow.npz"
            with Flow((12, 2, 10), .125, .005, 1., .01, boundary="channel",
                      marker_kernel="bao5") as flow:
                with self.assertRaises(ValueError):
                    flow.set_surface([], [], periodic_y=True)
                p = np.array([[2.51, -.2, 1.51], [8.49, 1.3, 7.49]])*flow.dx
                v, area = np.full_like(p, .01), np.ones(2)*flow.dx**2
                good = flow.trial(p, v, area)
                for shift in [[-.1,0.,0.], [.1,0.,0.], [0.,0.,.1], [0.,0.,-.1]]:
                    with self.assertRaises(RuntimeError):
                        flow.trial(p+shift, v, area)
                    with self.assertRaises(RuntimeError):
                        flow.commit()
                    np.testing.assert_array_equal(good, flow.trial(p, v, area))
                flow.rollback()
                np.testing.assert_array_equal(good, flow.trial(p, v, area))
                flow.commit()
                flow.save(path)
                with Flow.load(path) as replay:
                    self.assertEqual(replay.config, flow.config)
                    self.assertEqual(replay.config.marker_kernel, "bao5")
                    np.testing.assert_array_equal(flow.trial(p, v, area), replay.trial(p, v, area))

    def test_kernel_guards_and_restart(self):
        with self.assertRaises(ValueError):
            Flow(**config(marker_kernel="unknown"))
        with TemporaryDirectory() as d:
            path = Path(d)/"f.npz"
            with Flow(**config()) as baseline:
                self.assertEqual(baseline.config.marker_kernel, "roma")
                baseline.save(path)
            with np.load(path) as data:
                self.assertNotIn("marker_kernel", json.loads(str(data["metadata"]))["config"])
            with Flow((10, 1, 8), .125, .005, 1., .01, boundary="channel",
                      marker_kernel="linear") as flow:
                with self.assertRaises(ValueError):
                    flow.set_surface([], [], periodic_y=True)
                p = flow.dx*np.array([[1., 0., 0.], [8., 0., 7.]])
                v, area = np.full_like(p, .02), np.ones(2)*flow.dx**2
                first = flow.trial(p, v, area)
                for invalid in (p+[0., 0., -.01], p+[.01, 0., 0.], p*[1., np.nan, 1.]):
                    with self.assertRaises(RuntimeError):
                        flow.trial(invalid, v, area)
                    with self.assertRaises(RuntimeError):
                        flow.commit()
                    np.testing.assert_array_equal(first, flow.trial(p, v, area))
                flow.commit()
                flow.save(path)
                with Flow.load(path) as replay:
                    self.assertEqual(replay.config, flow.config)
                    self.assertEqual(replay.config.marker_kernel, "linear")
                    np.testing.assert_array_equal(flow.trial(p, v, area), replay.trial(p, v, area))

    def test_linear_sheet_refinement(self):
        coarse, fine = (sheet(n, marker_kernel="linear") for n in (12, 24))
        halfway = sheet(24, marker_kernel="linear", offset=.5)
        other = sheet(24, offset=.5)
        for key in ("velocity_relative_l2", "force_relative_error"):
            self.assertLess(fine[key], .15)
            self.assertLess(fine[key], .7*coarse[key])
            self.assertAlmostEqual(halfway[key], other[key])

    def test_wake_statistics(self):
        t = np.linspace(0., 40., 4001)
        cl = .7*np.sin(.4*np.pi*t+.2)
        drag = 1.4+.02*np.cos(.8*np.pi*t)
        wake = analyze(t, drag, cl)
        self.assertTrue(wake["settled"])
        self.assertEqual(wake["complete_cycles"], 7)
        self.assertAlmostEqual(wake["cd_mean"], 1.4)
        self.assertAlmostEqual(wake["cl_rms"], .7/math.sqrt(2.))
        self.assertAlmostEqual(wake["st"], .2)
        self.assertFalse(analyze(t, drag, np.zeros_like(t))["settled"])
        self.assertFalse(analyze(t, drag, cl*(.1+t))["settled"])


if __name__ == "__main__":
    unittest.main()
