"""Independent wall checks. The longer moving-force comparisons are separate."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from astra_les import Flow
from surface_study import box, couette, periodic_budget, ring, transverse, wing
from test_les import C, equilibrium, recursive_populations


def thin_plate_step(lower, upper, r, u, wall, recursive):
    """Brute-force line versus slab, independent of triangles and native direction order.

    This obstacle has no interior lattice sites. Each pair of opposing rays can
    hit opposite faces of a wall in one interval.
    """
    def populations(v):
        if recursive:
            return recursive_populations(r, v, np.zeros(r.shape+(3, 3)))
        return equilibrium(r, v)

    post = populations(u)
    moving = populations(np.broadcast_to(wall, u.shape))
    incoming = np.stack([np.roll(post[..., k], d, (0, 1, 2)) for k, d in enumerate(C)], axis=-1)
    xyz = np.indices(r.shape)
    force = np.zeros(3)
    count = 0
    cut = np.zeros(r.shape, dtype=bool)
    balance = 0.
    for k, d in enumerate(C):
        if not (d[0] or d[2]):
            continue
        lo = np.full(r.shape, -np.inf)
        hi = np.full(r.shape, np.inf)
        for axis in (0, 2):
            if d[axis]:
                a = (lower[axis]-xyz[axis])/d[axis]
                b = (upper[axis]-xyz[axis])/d[axis]
                lo = np.maximum(lo, np.minimum(a, b))
                hi = np.minimum(hi, np.maximum(a, b))
            else:
                hi[(xyz[axis] < lower[axis]) | (xyz[axis] > upper[axis])] = -np.inf
        hit = (lo > 0.) & (lo < 1.) & (lo < hi)
        q = lo[hit]
        count += len(q)
        cut |= hit
        j = np.flatnonzero(np.all(C == -d, axis=1)).item()
        f, g0 = post[..., k][hit], post[..., j][hit]
        next_f = np.roll(post[..., k], d, (0, 1, 2))[hit]
        du = (moving[..., j]-moving[..., k])[hit]
        g = np.where(q < .5, 2.*q*f+(1.-2.*q)*next_f+du, ((2.*q-1.)*g0+f+du)/(2.*q))
        g = .5*(g+g0)
        incoming[..., j][hit] = g
        force += d*np.sum(f+g)+wall*np.sum(g-f)
        balance += np.sum(g-f)
    rest = np.flatnonzero(np.all(C == 0, axis=1)).item()
    incoming[..., rest][cut] -= balance/np.sum(cut)
    density = incoming.sum(axis=-1)
    return density, (incoming@C)/density[..., None], force, balance, count, cut.sum()


def periodic(**options):
    args = dict(shape=(19, 1, 17), dx=.05, dt=.002, rho=2.5, nu=.002,
                boundary="periodic", collision="recursive")
    args.update(options)
    return Flow(**args)


class SharpWallTests(unittest.TestCase):
    def test_two_intersections_per_interval(self):
        lo, hi = (5.32, -.5, 8.14), (14.78, .5, 8.31)
        x, t = box(lo, hi, section=True)
        wall = np.array([.011, 0., -.007])
        for collision in ("regularized", "recursive"):
            with self.subTest(collision=collision), periodic(collision=collision) as f:
                speed = f.dx/f.dt
                rng = np.random.default_rng(439)
                r = rng.uniform(.99, 1.01, size=f.shape)
                u = rng.uniform(-.01, .01, size=f.shape+(3,))
                f.initialize(u*speed, r*f.rho)
                f.set_surface(x*f.dx, t, periodic_y=True)
                self.assertFalse(f.solid_mask().any())
                force = f.trial_surface(x*f.dx, np.broadcast_to(wall*speed, x.shape))
                f.commit()
                d = f.diagnostics()
                out = f.fields()
                ref = thin_plate_step(lo, hi, r, u, wall, collision == "recursive")
                r1, u1, reaction, balance, count, sites = ref
                self.assertGreater(count, 0)
                self.assertEqual((d["links"], d["sites"], d["fallback_links"]), (count, sites, 0))
                self.assertAlmostEqual(d["solid_volume"]/f.dx**3, (hi[0]-lo[0])*(hi[2]-lo[2]))
                # Mesh-edge tie breaking perturbs ray fractions by fractions of 1e-8.
                np.testing.assert_allclose(out["density"]/f.rho, r1, atol=3.e-10, rtol=0.)
                np.testing.assert_allclose(out["velocity"]/speed, u1, atol=3.e-10, rtol=0.)
                np.testing.assert_allclose(force.sum(axis=0)/(f.rho*f.dx**2*speed**2),
                                           reaction, atol=5.e-10, rtol=0.)
                self.assertAlmostEqual(d["wall_mass_error"]/(f.rho*f.dx**3), balance, delta=5.e-10)
                self.assertAlmostEqual(f.dt*(force @ (speed*wall)).sum(), d["ib_body_work"], places=14)

    def test_new_site_at_tied_face_uses_exterior_donors(self):
        # The lower face advances past z=6 under the deterministic +z
        # intersection tie break. Unshifted it still misses by 3e-10 dx.
        # All +z stencil links from the middle of this face enter solid.
        for collision in ("regularized", "recursive"):
            for planes in (1, 13):
                with self.subTest(collision=collision, planes=planes), periodic(
                        shape=(19, planes, 17), collision=collision) as f:
                    ymin, ymax = (-.5, .5) if planes == 1 else (3.4, 8.6)
                    lo, hi = (5.2, ymin, 5.99), (12.8, ymax, 10.37)
                    p, tri = box(lo, hi, section=(planes == 1))
                    p *= f.dx
                    v = np.zeros_like(p)
                    v[:, 2] = (.01-3.e-10)*f.dx/f.dt
                    x = p + f.dt*v
                    f.initialize(np.broadcast_to(v[0], f.shape+(3,)))
                    f.set_surface(p, tri, periodic_y=(planes == 1))
                    before = f.solid_mask()
                    self.assertTrue(before[9, planes//2, 6])
                    load = f.trial_surface(x, v)
                    info = f.diagnostics()
                    self.assertEqual(info["uncovered_sites"], 7*(1 if planes == 1 else 5))
                    self.assertEqual(info["covered_sites"], 0)
                    np.testing.assert_allclose(load.sum(axis=0), 0., atol=2.e-11)
                    f.rollback()
                    np.testing.assert_array_equal(before, f.solid_mask())
                    np.testing.assert_array_equal(load, f.trial_surface(x, v))
                    f.commit()
                    mask = f.solid_mask()
                    self.assertFalse(mask[9, planes//2, 6])
                    wet = before & ~mask
                    u = f.fields()["velocity"][wet]
                    np.testing.assert_allclose(u, np.broadcast_to(v[0], u.shape), atol=1.e-12)

    def test_genuine_sealed_gap_still_has_no_donor(self):
        # No surviving exterior site in the new subcell gap. Neither
        # another wall nor a solid neighbor is a permissible donor.
        a, t = box((5.2, -.5, 5.99), (12.8, .5, 10.37), section=True)
        b, s = box((5.2, -.5, 3.21), (12.8, .5, 5.84), section=True)
        with periodic() as f:
            p = np.vstack((a, b))*f.dx
            v = np.zeros_like(p)
            v[:len(a), 2] = .02*f.dx/f.dt
            f.set_surface(p, np.vstack((t, s+len(a))), periodic_y=True)
            before = f.solid_mask()
            with self.assertRaisesRegex(RuntimeError, "no exterior donor"):
                f.trial_surface(p+f.dt*v, v)
            f.rollback()
            np.testing.assert_array_equal(before, f.solid_mask())
            self.assertEqual(f.step, 0)

    def test_co_moving_uniform_load(self):
        for collision in ("regularized", "recursive"):
            for ratio in (1., 1.015):
                with self.subTest(collision=collision, ratio=ratio):
                    q = periodic_budget(ratio=ratio, disturbed=False, steps=40, collision=collision)
                    self.assertGreater(min(q["covers"], q["exposures"]), 0)
                    self.assertLess(q["max_total_component_N"], 1.e-11)
                    self.assertLess(q["max_node_error_N"], 1.e-11)
                    self.assertLess(q["max_density_ratio_error"], 2.e-12)
                    self.assertLess(q["max_lattice_speed_error"], 2.e-12)

    def test_periodic_budgets(self):
        q = periodic_budget()
        self.assertEqual((q["covers"], q["exposures"]), (88, 64))
        self.assertGreater(q["max_total_component_N"], .001)
        self.assertGreater(q["max_uncompensated_kg"], 1.e-8)
        self.assertLess(q["max_mass_kg"], 1.e-12)
        self.assertLess(q["max_impulse_Ns"], 1.e-12)
        self.assertLess(q["max_work_J"], 1.e-15)

    def test_deformation_and_power(self):
        with periodic(shape=(18, 16, 19)) as f:
            p, tri = box((5.2, 4.8, 5.3), (11.8, 10.2, 12.7))
            p *= f.dx
            f.set_surface(p, tri)
            initial = f.diagnostics()["solid_volume"]
            velocity = (p-p.mean(axis=0))*1.5
            scale = 1.+1.5*f.dt
            moved = p+velocity*f.dt
            force = f.trial_surface(moved, velocity)
            d = f.diagnostics()
            self.assertAlmostEqual(d["solid_volume"]/initial, scale**3, places=12)
            self.assertAlmostEqual(d["ib_body_work"], f.dt*np.sum(force*velocity), places=13)
            self.assertLess(d["ib_body_work"], 0.)
            f.commit()
            active = ~f.solid_mask()
            mass = f.fields()["density"][active].sum()*f.dx**3
            self.assertAlmostEqual(mass-f.rho*active.sum()*f.dx**3,
                                   (scale**3-1.)*initial*f.rho, places=13)

    def test_rotating_wall_shear(self):
        for collision in ("regularized", "recursive"):
            coarse, fine = (couette(n, collision=collision) for n in (4, 8))
            self.assertLess(fine["velocity_l2"], .006)
            self.assertLess(fine["velocity_l2"], .4*coarse["velocity_l2"])
            self.assertLess(abs(fine["torque_relative"]), .002)
            self.assertLess(abs(fine["outer_Nm"]/fine["exact_torque_Nm"]+1.), .002)
            self.assertAlmostEqual(fine["work_ratio"], 1.+fine["torque_relative"], places=12)


    def test_shape_guards(self):
        p, tri = box((4., 4., 4.), (7., 7., 7.))
        with periodic(shape=(13, 13, 13)) as f:
            p *= f.dx
            self.assertFalse(f.solid_mask().any())
            with self.assertRaises(RuntimeError):
                f.trial_surface(p, p)
            bad = tri.copy()
            bad[-1, 1] = -1
            with self.assertRaises(IndexError):
                f.set_surface(p, bad)
            for t in (tri[:-1], np.vstack((tri, tri[0])), tri.astype(float), tri[:, :2]):
                with self.assertRaises(ValueError):
                    f.set_surface(p, t)
            with self.assertRaises(RuntimeError):
                f.set_surface(p, tri[:, ::-1])
            with self.assertRaises(RuntimeError):
                f.set_surface(p-[2*f.dx, 0., 0.], tri)
            degenerate = p.copy()
            degenerate[1] = p[0]
            with self.assertRaises(RuntimeError):
                f.set_surface(degenerate, tri)
            with self.assertRaises(ValueError):
                f.set_surface(p, tri, periodic_y=True)
            f.set_surface(p, tri)
            self.assertEqual(f.solid_mask().sum(), 27)
            np.testing.assert_array_equal(f.trial_surface(p, np.zeros_like(p)), 0.)
            with self.assertRaises(RuntimeError):
                f.trial()
            with self.assertRaises(RuntimeError):
                f.commit()
            with self.assertRaises(RuntimeError):
                f.set_surface(p, tri)
            with self.assertRaises(RuntimeError):
                f.initialize(np.zeros(f.shape+(3,)))
            with self.assertRaises(RuntimeError):
                f.trial_surface(p, p*1.e4)
            with self.assertRaises(RuntimeError):
                f.trial_surface(p+np.array([.6*f.dx, 0., 0.]), p)
            with self.assertRaises(RuntimeError):
                f.trial_surface(p*np.nan, p)
            self.assertEqual(f.step, 0)
            np.testing.assert_array_equal(f.trial_surface(p, np.zeros_like(p)), 0.)
            f.commit()

    def test_section_guards_and_fallback(self):
        a, ta = box((5., -.5, 5.1), (13., .5, 7.8), section=True)
        b, tb = box((5., -.5, 8.2), (13., .5, 10.9), section=True)
        x = np.vstack((a, b))
        t = np.vstack((ta, tb+len(a)))
        with periodic() as f:
            p = x*f.dx
            with self.assertRaises(ValueError):
                f.set_surface(p, t)
            with self.assertRaises(ValueError):
                f.set_surface(p*1.01, t, periodic_y=True)
            with self.assertRaises(ValueError):
                f.set_surface(p, t[1:], periodic_y=True)
            f.set_surface(p, t, periodic_y=True)
            moved = p.copy()
            moved[0, 0] += .01*f.dx
            with self.assertRaises(RuntimeError):
                f.trial_surface(moved, np.zeros_like(p))
            with self.assertRaises(RuntimeError):
                f.trial_surface(p, p)
            f.trial_surface(p, np.zeros_like(p))
            self.assertGreater(f.diagnostics()["fallback_links"], 0)
            f.commit()
            self.assertFalse(f.solid_mask()[9, 0, 8])
            self.assertTrue(f.solid_mask()[9, 0, 7])

    def test_restart_and_repeated_trials(self):
        with TemporaryDirectory() as folder, periodic(boundary="radiation", velocity=(.8, 0., 0.),
                                                      gust_amplitude=.04, gust_frequency=4.) as f:
            path = Path(folder)/"flow.npz"
            p, tri = ring(2.3*f.dx, f.dx, 40)
            p += np.array([9., 0., 8.15])*f.dx
            f.set_surface(p, tri, periodic_y=True)
            f.save(path)
            v = np.zeros_like(p)
            v[:, 2] = 2.4
            x = p+f.dt*v
            with Flow.load(path) as g:
                np.testing.assert_array_equal(g.trial_surface(x, v), f.trial_surface(x, v))
            f.commit()
            mask = f.solid_mask()
            current = f.fields()
            last = f.diagnostics()
            y = x+f.dt*v
            first = f.trial_surface(y, v)
            target = f.diagnostics()
            self.assertGreater(target["covered_sites"]+target["uncovered_sites"], 0)
            f.trial_surface(p, -v)
            np.testing.assert_array_equal(mask, f.solid_mask())
            np.testing.assert_array_equal(current["pressure"], f.fields()["pressure"])
            np.testing.assert_array_equal(first, f.trial_surface(y, v))
            self.assertEqual(target, f.diagnostics())
            f.rollback()
            self.assertEqual(last, f.diagnostics())
            f.trial_surface(p, -v)
            with self.assertRaises(RuntimeError):
                f.trial_surface(p+3.*f.dx, v)
            with self.assertRaises(RuntimeError):
                f.commit()
            self.assertEqual(last, f.diagnostics())
            f.trial_surface(p, -v)
            f.save(path)  # only accepted state, including link memory
            with Flow.load(path, threads=1) as g:
                self.assertEqual(last, g.diagnostics())
                np.testing.assert_array_equal(mask, g.solid_mask())
                for h in (f, g):
                    np.testing.assert_array_equal(first, h.trial_surface(y, v))
                    h.commit()
                self.assertEqual(target, g.diagnostics())
                self.assertEqual(target, f.diagnostics())
                self.assertFalse(np.array_equal(mask, g.solid_mask()))
                for k in current:
                    np.testing.assert_array_equal(f.fields()[k], g.fields()[k])
                np.testing.assert_array_equal(f.trial_surface(x, -v), g.trial_surface(x, -v))
            with np.load(path) as data:
                payload = dict(data)
            info = json.loads(str(payload["metadata"]))
            self.assertEqual(info["version"], 4)
            payload["surface_history"] = payload["surface_history"][:-1]
            np.savez(path, **payload)
            with self.assertRaises(ValueError):
                Flow.load(path)

    def test_heaving_wing_geometry(self):
        p, tri = wing()
        self.assertEqual((len(p), len(tri)), (866, 1728))
        # 16 intervals per chord, with the same sub-cell staggering as heave().
        with Flow((29, 42, 13), .005, .00004, 1.2, 1.5e-5, boundary="periodic",
                  origin=(-.025, -.0225, -.0275), collision="recursive") as f:
            f.set_surface(p, tri)
            d = f.diagnostics()
            self.assertEqual((d["solid_sites"], d["links"]), (608, 5514))
            np.testing.assert_array_equal(f.trial_surface(p, np.zeros_like(p)), 0.)
            f.commit()

    def test_low_viscosity_wall(self):
        history = transverse(steps=3200)
        self.assertLess(history[-1]["peak_transverse_m_s"], history[0]["peak_transverse_m_s"])
        self.assertLess(abs(history[-1]["force_y_N"]), 1.e-9)


if __name__ == "__main__":
    unittest.main()
