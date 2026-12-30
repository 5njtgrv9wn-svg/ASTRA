"""Independent checks of the optional uniform-grid WALE closure and its transactions."""

import itertools
import json
import unittest
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from astra_les import Flow
from refined_les import RefinedFlow
from surface_study import box
from test_les import C, H, W, config, equilibrium, markers, recursive_populations


def wale(**kw):
    args = config(sgs="wale", cs=0., cw=.5, boundary="periodic")
    args.update(kw)
    return Flow(**args)


def viscosity(gradient, h, cw):
    """Nicoud & Ducros Eq. 13 in SI units using the full matrix expression."""
    axes = (-1, -2)
    square = gradient @ gradient
    strain = .5*(gradient + gradient.swapaxes(*axes))
    sd = .5*(square + square.swapaxes(*axes))
    sd -= np.eye(3)*np.trace(square, axis1=-2, axis2=-1)[..., None, None]/3
    a = np.sum(strain**2, axis=axes)
    b = np.sum(sd**2, axis=axes)
    den = a**2.5+b**1.25
    return (cw*h)**2*np.divide(b**1.5, den, out=np.zeros_like(den), where=den > 0)


def periodic_step(populations, flow):
    """Periodic pull, tensor closure and regularization in an independent D3Q19 order."""
    f = np.stack([np.roll(populations[..., i], c, (0, 1, 2)) for i, c in enumerate(C)], axis=-1)
    rho = f.sum(axis=-1)
    u = (f @ C)/rho[..., None]
    velocity = (flow.dx/flow.dt)*u
    g = np.stack([(np.roll(velocity, -1, i)-np.roll(velocity, 1, i))/(2*flow.dx)
                  for i in range(3)], axis=-1)
    eddy = viscosity(g, flow.dx, flow.config.cw)
    tau = .5+3*(flow.nu+eddy)*flow.dt/flow.dx**2
    eq = equilibrium(rho, u)
    p = np.einsum("...q,qi,qj->...ij", f-eq, C, C)
    p -= np.trace(p, axis1=-2, axis2=-1)[..., None, None]*np.eye(3)/3
    p *= (1-1/tau)[..., None, None]
    if flow.config.collision == "recursive":
        post = recursive_populations(rho, u, p)
    else:
        post = eq+4.5*W*np.einsum("...ij,qij->...q", p, H)
    return post, velocity, flow.rho*rho, eddy


def cuboid_reference(flow, p, command):
    """Differentiate accepted velocity using analytical axis/box intersections.

    A face occludes a link even when the next grid point is also fluid.
    No access to ASTRA cut records, wall gradients or stencil weights.
    """
    u = flow.fields()["velocity"]
    xyz = np.moveaxis(np.indices(flow.shape, dtype=float), 0, -1)
    lo, hi = p.min(axis=0), p.max(axis=0)
    inside = (xyz > lo) & (xyz < hi)
    assert_array_equal(flow.solid_mask(), inside.all(axis=-1))
    derivatives = []
    for axis in range(3):
        other = np.delete(inside, axis, axis=-1).all(axis=-1)
        at = []
        distance = np.zeros(flow.shape)
        for sign, wall in ((1, lo), (-1, hi)):
            delta = sign*(wall[axis]-xyz[..., axis])
            hit = (delta > 0.) & (delta < 1.) & other
            points = xyz[hit]
            points[:, axis] = wall[axis]
            value = np.roll(u, -sign, axis=axis)
            value[hit] = command(points)
            at.append(value)
            distance += np.where(hit, delta, 1.)
        derivatives.append((at[0]-at[1])/(flow.dx*distance[..., None]))
    expected = viscosity(np.stack(derivatives, axis=-1), flow.dx, flow.config.cw)
    expected[inside.all(axis=-1)] = 0.
    if flow.config.boundary != "periodic":
        expected[[0, -1]] = expected[[1, -2]]
    return expected


def balance(flow):
    d = flow.diagnostics()
    field = flow.fields()
    fluid = ~flow.solid_mask()
    r = field["density"][fluid]
    mass = flow.dx**3*r.sum()+d["surface_reference_density"]*(
        (~fluid).sum()*flow.dx**3-d["solid_volume"])
    return mass, flow.dx**3*(r[:, None]*field["velocity"][fluid]).sum(axis=0)


class WaleTests(unittest.TestCase):
    def test_configuration_and_size_guards(self):
        args = config(sgs="wale", cs=0., cw=.5)
        for name, bad in (("sgs", ("WALE", "dynamic", False, None)),
                          ("cw", (None, False, True, "0.5", 0., 1.e-200, -.1, 1.1, np.inf, np.nan)),
                          ("cs", (True, False, .16, np.nan)), ("boundary", ("channel",))):
            for value in bad:
                with self.subTest(name=name, value=value), self.assertRaises(ValueError):
                    Flow(**{**args, name: value})
        with self.assertRaisesRegex(ValueError, "cw"):
            Flow(**config(cw=.5))
        legacy = SimpleNamespace(astra_les_trial=None)
        with patch("astra_les._library", return_value=legacy), self.assertRaisesRegex(RuntimeError, "rebuilding"):
            wale()
        with self.assertRaisesRegex(ValueError, "uniform grid"):
            RefinedFlow(**args, fine_box=((0, 0, 0), (10, 7, 8)))
        with self.assertRaisesRegex(ValueError, "uniform grid"):
            RefinedFlow.grid_bytes((11, 8, 9), sgs="wale", fine_box=((0, 0, 0), (10, 7, 8)))
        with self.assertRaisesRegex(ValueError, "WALE"):
            Flow.grid_bytes((4, 1, 4), "channel", sgs="wale")
        for bc in ("periodic", "open", "radiation"):
            shape = (11, 8, 9)
            self.assertEqual(Flow.grid_bytes(shape, bc, sgs="wale")-Flow.grid_bytes(shape, bc),
                             24*np.prod(shape))
        with wale() as f:
            p, tri = box((3., 3., 3.), (5., 4., 5.))
            with self.assertRaisesRegex(ValueError, "exterior"):
                f.set_surface(p*f.dx+f.origin, tri, interior=True)
        with Flow(**config()) as legacy:
            self.assertEqual(legacy.config.sgs, "smagorinsky")
            self.assertIsNone(legacy.config.cw)
            self.assertFalse({"sgs", "cw", "marker_kernel"} & asdict(legacy.config).keys())

    def test_restart_discriminator_and_coefficient(self):
        with TemporaryDirectory() as folder, wale(cw=.41, marker_kernel="linear") as f:
            path = Path(folder)/"data"
            f.initialize(np.random.default_rng(765).uniform(-.03, .03, f.shape+(3,)))
            f.trial()
            f.commit()
            f.save(path)
            with Flow.load(path) as g:
                self.assertEqual(asdict(f.config), asdict(g.config))
                for _ in range(3):
                    assert_array_equal(f.trial(*markers(f)), g.trial(*markers(g)))
                    f.commit()
                    g.commit()
                for k, v in f.fields().items():
                    assert_array_equal(v, g.fields()[k])
            with np.load(path, allow_pickle=False) as d:
                original, state = str(d["metadata"].item()), d["state"]
            for key, value in (("cw", None), ("cw", 0.), ("cw", float("inf")), ("cs", .16),
                               ("sgs", None), ("sgs", "smagorinsky"), ("boundary", "channel"),
                               ("collision", None), ("boundary", None), ("marker_kernel", None),
                               ("version", 3), ("version", 8), ("bulk_tau", 1.)):
                meta = json.loads(original)
                obj = meta if key in ("version", "bulk_tau") else meta["config"]
                if value is None:
                    del obj[key]
                else:
                    obj[key] = value
                with path.open("wb") as stream:
                    np.savez(stream, state=state, metadata=json.dumps(meta))
                with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                    Flow.load(path)
            state[-1, 0, 0, 0] = -1.
            with path.open("wb") as stream:
                np.savez(stream, state=state, metadata=original)
            with self.assertRaisesRegex(RuntimeError, "invalid checkpoint state"):
                Flow.load(path)

    def test_3d_tensor_collision_in_si(self):
        for mode in ("regularized", "recursive"):
            with self.subTest(mode=mode), wale(collision=mode, cw=.43) as f:
                rng = np.random.default_rng(91348)
                u = rng.uniform(-.021, .021, f.shape+(3,))
                rho = rng.uniform(.996, 1.004, f.shape)
                f.initialize(u*f.dx/f.dt, rho*f.rho)
                pop = equilibrium(rho, u)
                if mode == "recursive":
                    pop = recursive_populations(rho, u, np.zeros(f.shape+(3, 3)))
                for _ in range(4):
                    pop, speed, density, eddy = periodic_step(pop, f)
                    f.trial()
                    f.commit()
                    fields = f.fields()
                    assert_allclose(fields["density"], density, rtol=3e-14)
                    assert_allclose(fields["velocity"], speed, rtol=1e-12, atol=1e-13)
                    assert_allclose(fields["nu_sgs"], eddy, rtol=1e-11, atol=3e-15)
                    self.assertGreater(eddy.max(), 1.e-4)

    def test_affine_gradients_and_unit_scaling(self):
        # Equilibrium pull of u=Gx at unit density. D3Q19 quadrature integrates
        # fourth moments exactly. The new momentum is [(1-trG)I-G] Gx.
        gradients = (
            [[0., 1., 0.], [0., 0., 0.], [0., 0., 0.]],  # simple shear
            [[0., -1., 0.], [1., 0., 0.], [0., 0., 0.]],  # rotation
            [[2., 0., 0.], [0., -1., 0.], [0., 0., -1.]],  # extension
            [[.4, -.2, .7], [.8, .3, -.6], [.7, -.4, .2]],  # non-zero divergence
        )
        for (dx, dt), gradient in itertools.product(((.037, .001), (.072, .001), (.037, .002)),
                                                     gradients):
            with self.subTest(dx=dx, dt=dt, gradient=gradient), wale(dx=dx, dt=dt) as f:
                g = np.asarray(gradient)*dt
                xyz = np.moveaxis(np.indices(f.shape), 0, -1)-np.array(f.shape)//2
                f.initialize((xyz @ g.T)*(dx/dt))
                f.trial()
                f.commit()
                tr = np.trace(g)
                r = 1-tr+.5*(tr**2+np.trace(g @ g))
                expected = ((1-tr)*np.eye(3)-g) @ g/(dt*r)
                inner = np.s_[2:-2, 2:-2, 2:-2]
                fields = f.fields()
                assert_allclose(fields["density"][inner], r*f.rho, rtol=1e-13)
                assert_allclose(fields["velocity"][inner], xyz[inner] @ expected.T*dx, atol=1e-13)
                assert_allclose(fields["nu_sgs"][inner], viscosity(expected, dx, f.config.cw),
                                rtol=2e-11, atol=5e-16)

    def test_manufactured_wall_limit(self):
        # No-slip plane z=0. u=(a z,b x z,0) has Sd:Sd=(a b z)^2/2.
        # At fixed dt, halve h and sample one interval from the virtual wall.
        rates = []
        for dx in (.04, .02, .01):
            with wale(shape=(9, 9, 9), dx=dx, dt=.001) as f:
                x, _, z = (np.indices(f.shape)-4)*dx
                vel = np.stack((5*z, 2*x*z, np.zeros_like(z)), axis=-1)
                f.initialize(vel)
                f.trial()
                f.commit()
                rates.append(f.fields()["nu_sgs"][4, 4, 5]/dx**2)
        self.assertGreater(min(rates), 0.)
        assert_allclose(np.divide(rates[:-1], rates[1:]), 8., rtol=1.e-3)

    def test_uniform_translation_through_stationary_padding(self):
        # A translating closed skin crosses grid sites in co-moving fluid.
        # Inactive nodes contain rest populations and cannot be gradient donors.
        p, faces = box((3.96, 3.4, 4.04), (11.96, 7.7, 8.04))
        move = np.array([.035, .012, -.03])
        with wale(shape=(17, 13, 15), collision="recursive") as f:
            u = move*f.dx/f.dt
            f.initialize(np.broadcast_to(u, f.shape+(3,)))
            f.set_surface(p*f.dx+f.origin, faces)
            for i in range(1, 5):
                force = f.trial_surface((p+i*move)*f.dx+f.origin, np.broadcast_to(u, p.shape))
                f.commit()
                assert_allclose(force, 0., atol=5.e-12)
                field = f.fields()
                self.assertLess(field["nu_sgs"].max(), 1.e-15)
                active_u = field["velocity"][~f.solid_mask()]
                assert_allclose(active_u, np.broadcast_to(u, active_u.shape), atol=1.e-13)

    def test_preprojection_marker_trials(self):
        for kernel in ("roma", "linear", "bao5"):
            with self.subTest(kernel=kernel), wale(marker_kernel=kernel) as f, wale() as free:
                u = np.random.default_rng(113).normal(0., .1, f.shape+(3,))
                f.initialize(u)
                free.initialize(u)
                free.trial()
                free.commit()
                x, v, a = markers(f)
                target = f.trial(x, v, a)
                f.trial(x+.1*f.dx, .5*v, a)
                assert_array_equal(f.trial(x, v, a), target)
                self.assertEqual(f.fields()["nu_sgs"].max(), 0.)
                f.commit()
                assert_array_equal(f.fields()["nu_sgs"], free.fields()["nu_sgs"])
                self.assertGreater(np.linalg.norm(f.fields()["velocity"]-free.fields()["velocity"]), .1)
                self.assertEqual(f.config.marker_kernel, kernel)
                with TemporaryDirectory() as folder:
                    path = Path(folder)/"markers"
                    f.save(path)
                    with Flow.load(path) as restored:
                        self.assertEqual(asdict(f.config), asdict(restored.config))
                        assert_array_equal(f.trial(x, v, a), restored.trial(x, v, a))

    def test_3d_wall_and_boundary_stencils(self):
        # Minimum x clearance touches both end-plane stress extrapolations.
        p, faces = box((2.67, 3.41, 4.1), (13.38, 7.78, 9.71))

        def command(x):
            return .01*(x-6.) @ np.array([[1., 0., 1.], [0., .1, -.4], [-1., 1., 0.]])

        for bc in ("open", "periodic", "radiation"):
            with self.subTest(boundary=bc), wale(shape=(17, 13, 15), boundary=bc) as f:
                f.initialize(np.random.default_rng(97).uniform(-.12, .12, f.shape+(3,)))
                x = f.origin+p*f.dx
                f.set_surface(x, faces)
                for _ in range(3):
                    f.trial_surface(x, command(p))
                    f.commit()
                    visc = f.fields()["nu_sgs"]
                    self.assertEqual(visc[f.solid_mask()].max(), 0.)
                    assert_allclose(visc, cuboid_reference(f, p, command), atol=3e-11, rtol=1e-7)

    def test_thin_section_both_sides_fluid(self):
        p, faces = box((5.13, -.5, 8.11), (14.77, .5, 8.35), section=True)
        with wale(shape=(19, 1, 17), collision="recursive") as f:
            x = f.origin+p*f.dx
            f.initialize(np.random.default_rng(17).normal(0., .09, f.shape+(3,)))
            f.set_surface(x, faces, periodic_y=True)
            self.assertFalse(f.solid_mask().any())
            f.trial_surface(x, np.zeros_like(p))
            f.commit()
            expected = cuboid_reference(f, p, np.zeros_like)
            assert_allclose(f.fields()["nu_sgs"], expected, atol=3e-11, rtol=1e-7)

    def test_collapsed_stencil_rejects_only_the_trial(self):
        # Both directions from z=8 hit a wall within a few billionths
        # of a spacing. A secant there would amplify the raster tie shift.
        a, ta = box((5.3, -.5, 3.4), (12.6, .5, 8-2.5e-9), section=True)
        b, tb = box((5.3, -.5, 8+2.5e-9), (12.6, .5, 12.9), section=True)
        p = np.vstack((a, b))
        with wale(shape=(18, 1, 17)) as f:
            v = np.zeros_like(p)
            x = f.origin+p*f.dx
            f.set_surface(x, np.vstack((ta, len(a)+tb)), periodic_y=True)
            self.assertFalse(f.solid_mask()[9, 0, 8])
            with self.assertRaisesRegex(RuntimeError, "vanishing WALE stencil"):
                f.trial_surface(x, v)
            with self.assertRaises(RuntimeError):
                f.commit()
            self.assertEqual(f.step, 0)
            v[:len(a), 2] = -.025*f.dx/f.dt
            v[len(a):, 2] = .025*f.dx/f.dt
            result = f.trial_surface(x+v*f.dt, v)
            f.rollback()
            assert_array_equal(f.trial_surface(x+v*f.dt, v), result)

    def test_occupancy_change_replay_and_budgets(self):
        p, faces = box((3.98, 3.14, 4.79), (11.98, 7.65, 9.45))
        with TemporaryDirectory() as folder, wale(shape=(17, 13, 15), collision="recursive") as f:
            path = Path(folder)/"restart"
            x = f.origin+p*f.dx
            f.initialize(np.random.default_rng(78).normal(0., .011, f.shape+(3,)))
            f.set_surface(x, faces)
            initial_mass, P = balance(f)
            dp = np.broadcast_to([.033, .001, -.002], p.shape)
            velocity = dp*f.dx/f.dt
            result = f.trial_surface(x+dp*f.dx, velocity)
            f.trial_surface(x-dp*f.dx, -velocity)
            assert_array_equal(result, f.trial_surface(x+dp*f.dx, velocity))
            f.save(path)
            with Flow.load(path) as replay:
                self.assertEqual(f.config, replay.config)
                self.assertEqual(replay.step, 0)
                f.rollback()
                with self.assertRaisesRegex(RuntimeError, "half a cell"):
                    f.trial_surface(x+f.dx, velocity)
                with self.assertRaises(RuntimeError):
                    f.commit()
                for i in range(1, 4):
                    dest = x+i*dp*f.dx
                    force = f.trial_surface(dest, velocity)
                    assert_array_equal(force, replay.trial_surface(dest, velocity))
                    f.commit()
                    replay.commit()
                    d = f.diagnostics()
                    if i == 1:
                        self.assertGreater(min(d["covered_sites"], d["uncovered_sites"]), 0)
                        assert_array_equal(result, force)
                    for k, value in f.fields().items():
                        assert_array_equal(replay.fields()[k], value)
                    mass, new = balance(f)
                    self.assertAlmostEqual(mass, initial_mass, delta=1.e-12)
                    assert_allclose(new-P+f.dt*force.sum(axis=0), d["wall_transport_impulse"], atol=2.e-13)
                    self.assertAlmostEqual(d["ib_body_work"], f.dt*np.sum(force*velocity), delta=1.e-14)
                    P = new
                    expected = cuboid_reference(f, p+i*dp, lambda x: np.broadcast_to(velocity[0], x.shape))
                    assert_allclose(f.fields()["nu_sgs"], expected, atol=3e-11, rtol=1e-7)
            f.save(path)
            with Flow.load(path) as resumed:
                dest = x+4*dp*f.dx
                assert_array_equal(f.trial_surface(dest, velocity), resumed.trial_surface(dest, velocity))
                f.commit()
                resumed.commit()
                for k, value in f.fields().items():
                    assert_array_equal(resumed.fields()[k], value)


if __name__ == "__main__":
    unittest.main()
