"""Independent checks on both sides of closed sharp boundaries."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from astra_les import Flow
from cavity_study import ALPHA, bessel, compress, whirl
from surface_study import box, periodic_budget


def volume(p, triangles):
    a, b, c = p[triangles].transpose(1, 0, 2)
    return np.sum(np.cross(a, b)*c)/6.


def solve(shape=(20, 18, 17), **options):
    return Flow(shape, .025, .001, 2., .015, boundary="periodic", **options)


class Cavity(unittest.TestCase):

    def test_same_surface_opposite_pressure_work(self):
        p, tri = box([.12, .104, .131], [.356, .309, .310])
        p[4] += [.002, -.011, .023]
        virtual = np.random.default_rng(14).normal(size=p.shape)
        epsilon = 1.e-6
        dv = (volume(p+epsilon*virtual, tri)-volume(p-epsilon*virtual, tri))/(2*epsilon)
        masks, forces = [], []
        for interior in [False, True]:
            with solve() as f:
                pressure = 2.5
                rho = f.rho+3*pressure/(f.dx/f.dt)**2
                f.initialize(np.zeros(f.shape+(3,)), np.full(f.shape, rho))
                f.set_surface(p, tri, interior=interior)
                self.assertEqual(interior, f.interior)
                masks.append(f.solid_mask())
                forces.append(f.trial_surface(p, np.zeros_like(p)))
                diag = f.diagnostics()
                self.assertTrue(np.allclose(np.sum(forces[-1], axis=0), 0., atol=1.e-12))
                sign = 1 if interior else -1
                self.assertAlmostEqual(np.sum(forces[-1]*virtual), sign*pressure*dv, places=9)
                key = "fluid_volume" if interior else "solid_volume"
                self.assertAlmostEqual(diag[key], volume(p, tri), places=14)
        np.testing.assert_array_equal(masks[0], ~masks[1])
        np.testing.assert_allclose(forces[0], -forces[1], rtol=0., atol=2.e-12)

    def test_pressure_release_and_viscous_decay(self):
        self.assertLess(abs(bessel(1, ALPHA)), 1.e-13)
        row = compress(6, .001)
        self.assertLess(row["wall_work_J"], 0.)
        self.assertLess(abs(row["relative_pressure_error"]), .004)
        self.assertLess(row["relative_traction_error"], 1.e-5)
        self.assertLess(row["sampled_mass_error_kg"], 1.e-11)
        a, b = whirl(6), whirl(8)
        self.assertLess(abs(b["relative_rate_error"]), .006)
        self.assertLess(b["final_relative_velocity_error"], .03)
        self.assertLess(b["final_relative_velocity_error"], a["final_relative_velocity_error"])
        self.assertLess(b["sampled_angular_balance"], 1.e-10)
        self.assertLess(abs(b["torque_impulse_relative_error"]), .01)

    def test_motion_through_site_changes(self):
        for collision in ("regularized", "recursive"):
            for disturbed in (True, False):
                row = periodic_budget((.015, .008, -.019), steps=80, ratio=1.01,
                                      interior=True, disturbed=disturbed, collision=collision)
                self.assertGreater(min(row["covers"], row["exposures"]), 0)
                self.assertLess(row["max_mass_kg"], 1.e-13)
                self.assertLess(row["max_impulse_Ns"], 1.e-13)
                self.assertLess(row["max_work_J"], 1.e-13)
                if not disturbed:
                    self.assertLess(row["max_node_error_N"], 1.e-10)
                    self.assertLess(row["max_density_ratio_error"], 1.e-11)
                    self.assertLess(row["max_lattice_speed_error"], 1.e-11)

    def test_rejection_restore_and_background(self):
        p, tri = box([.1251, .09, .111], [.323, .303, .27])
        with TemporaryDirectory() as folder, solve(collision="recursive") as f:
            path = Path(folder)/"test.npz"
            f.set_surface(p, tri, interior=True)
            velocity = np.zeros_like(p)+[.31, .04, .01]
            v = f.trial_surface(p-velocity*f.dt, -velocity)
            self.assertGreater(f.diagnostics()["uncovered_sites"], 0)
            self.assertGreater(np.linalg.norm(v), 0.)
            f.rollback()
            self.assertEqual(f.step, 0)
            np.testing.assert_array_equal(v, f.trial_surface(p-velocity*f.dt, -velocity))
            f.commit()
            before = f.fields()
            self.assertTrue(np.all(before["velocity"][f.solid_mask()] == 0.))
            with self.assertRaisesRegex(RuntimeError, "half a cell"):
                f.trial_surface(p+f.dx, velocity)
            with self.assertRaises(RuntimeError):
                f.commit()
            f.rollback()
            f.trial_surface(p, velocity)
            f.save(path)
            v = f.trial_surface(p-2*f.dt*velocity, -velocity)
            with Flow.load(path) as g:
                self.assertTrue(g.interior)
                self.assertEqual(g.step, 1)
                surface, cells = g.surface_mesh()
                np.testing.assert_array_equal(surface, p-velocity*f.dt)
                np.testing.assert_array_equal(cells, tri)
                surface[:] = 0.
                np.testing.assert_array_equal(g.surface_mesh()[0], p-velocity*f.dt)
                np.testing.assert_array_equal(g.solid_mask(), f.solid_mask())
                np.testing.assert_array_equal(g.fields()["density"], before["density"])
                np.testing.assert_array_equal(v, g.trial_surface(p-2*g.dt*velocity, -velocity))
                f.commit()
                g.commit()
                np.testing.assert_array_equal(f.fields()["velocity"], g.fields()["velocity"])
            with np.load(path) as data:
                payload = dict(data)
            meta = json.loads(str(payload["metadata"]))
            meta["last"]["fluid_volume"] *= 2.
            payload["metadata"] = json.dumps(meta)
            np.savez(path, **payload)
            with self.assertRaisesRegex(ValueError, "volume"):
                Flow.load(path)

    def test_underresolved_neck(self):
        # A single watertight shell can have two disconnected pools on
        # the lattice. The 10 mm passage misses every 25 mm lattice line.
        positions = [.091, .144, .190, .250, .288, .368]
        widths = [.046, .046, .005, .005, .046, .046]
        points = np.array([[x, .2125+y, .2125+z] for x, w in zip(positions, widths)
                           for y in (-w, w) for z in (-w, w)])
        _, t = box([0.]*3, [1.]*3)
        tri = np.vstack([t[:2], *(t[4:]+4*i for i in range(5)), t[2:4]+16])
        with solve() as f:
            with self.assertRaisesRegex(RuntimeError, "disconnected fluid"):
                f.set_surface(points, tri, interior=True)
            # The same indexing with a wider neck resolves as one fluid.
            points[8:16, 1:] = .2125+(points[8:16, 1:]-.2125)*4.
            f.set_surface(points, tri, interior=True)
            with self.assertRaisesRegex(RuntimeError, "disconnected fluid"):
                narrow = points.copy()
                narrow[8:16, 1:] = .2125+(points[8:16, 1:]-.2125)*.5
                f.trial_surface(narrow, np.zeros_like(points))
            f.rollback()
            f.trial_surface(points, np.zeros_like(points))
            f.commit()

    def test_bad_interior_geometry(self):
        x, t = box([.10]*3, [.16]*3)
        with solve() as f:
            with self.assertRaisesRegex(ValueError, "boolean"):
                f.set_surface(x, t, interior="yes")
            with self.assertRaisesRegex(RuntimeError, "winding"):
                f.set_surface(x, t[:, ::-1], interior=True)
            with self.assertRaisesRegex(ValueError, "one connected"):
                f.set_surface(np.vstack([x, x+.12]), np.vstack([t, t+8]), interior=True)
            with self.assertRaisesRegex(RuntimeError, "no lattice links"):
                f.set_surface(*box([.107]*3, [.114]*3), interior=True)
            f.set_surface(x, t, interior=True)
        with Flow((20, 18, 17), .025, .001, 2., .015, boundary="open") as f:
            with self.assertRaisesRegex(ValueError, "periodic"):
                f.set_surface(x, t, interior=True)
        with solve((20, 1, 17)) as f:
            with self.assertRaisesRegex(ValueError, "3-D"):
                f.set_surface(x, t, interior=True, periodic_y=True)


if __name__ == "__main__":
    unittest.main()
