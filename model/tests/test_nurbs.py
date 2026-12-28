import math
import random
import unittest

from model import geometry as g
from model import nurbs
from model.nurbs import NurbsCurve, NurbsSurface

R = math.sqrt(0.5)
QUARTER = ([(1, 0), (1, 1), (0, 1)], [1, R, 1])      # exact rational quarter circle


def cylinder(length=2.0):
    pts, w = QUARTER
    return NurbsSurface(2, 1, [0, 0, 0, 1, 1, 1], [0, 0, 1, 1],
                        [[(x, y, 0), (x, y, length)] for x, y in pts],
                        [[a, a] for a in w])


def sphere_octant():
    """Unit sphere, x, y, z >= 0; u is longitude, v goes from the equator to the pole."""
    pts, w = QUARTER
    return NurbsSurface(
        2, 2, [0, 0, 0, 1, 1, 1], [0, 0, 0, 1, 1, 1],
        [[(x * r, y * r, z) for r, z in pts] for x, y in pts],
        [[a * b for b in w] for a in w])


def wavy(rational=True, nu=9, nv=7):
    """Bicubic surface with uneven knots; no exact shape, used for derivatives."""
    rnd = random.Random(3)

    def knots(n):
        return [0] * 4 + sorted(rnd.uniform(0, 5) for _ in range(n - 4)) + [5] * 4
    pts = [[(i + rnd.uniform(-.2, .2), j + rnd.uniform(-.2, .2), rnd.uniform(-.5, .5))
            for j in range(nv)] for i in range(nu)]
    w = [[rnd.uniform(.5, 2) if rational else 1 for _ in range(nv)] for _ in range(nu)]
    return NurbsSurface(3, 3, knots(nu), knots(nv), pts, w)


def thin_wing(sections=5):
    """Closed thin section (sharp trailing edge, 60 points), tapered and swept."""
    n = 60
    sec = []
    for i in range(n + 1):
        a = 2 * math.pi * i / n
        x = 0.5 * (1 + math.cos(a))
        sec.append((x, -0.06 * math.sin(a) * (1 - math.cos(a)) / 1.3))
    pts = [[(0.5 * y + x * (1 - 0.4 * y), y, z * (1 - 0.4 * y))
            for y in (1.5 * j / (sections - 1) for j in range(sections))]
           for x, z in sec]
    ku = [0] * 4 + [(i + 1) / (n - 2) for i in range(n - 3)] + [1] * 4
    kv = [0] * 4 + [(j + 1) / (sections - 3) for j in range(sections - 4)] + [1] * 4
    return NurbsSurface(3, 3, ku, kv, pts)


class Curves(unittest.TestCase):
    def test_quarter_circle(self):
        pts, w = QUARTER
        c = NurbsCurve(2, [2, 2, 2, 7, 7, 7], [(x, y, 0) for x, y in pts], w)
        self.assertEqual(c._point(0.0), (1.0, 0.0, 0.0))
        self.assertEqual(c._point(1.0), (0.0, 1.0, 0.0))
        for i in range(101):
            p, d = c._point(i/100), c._deriv(i/100)
            self.assertAlmostEqual(g.norm(p), 1.0, 14)
            self.assertAlmostEqual(g.dot(p, d), 0.0, 13)
        self.assertAlmostEqual(c._point(0.5)[0], R, 15)

    def test_arc_any_sweep(self):
        for sweep in (0.3, 2.0, -3.0, 2 * math.pi):
            c = nurbs.arc((1, 2), 3.0, 0.4, sweep, z=5.0)
            for i in range(41):
                x, y, z = c._point(i/40)
                self.assertAlmostEqual(math.hypot(x - 1, y - 2), 3.0, 13)
                self.assertAlmostEqual(z, 5.0, 14)
            x, y, _ = c._point(1.0)
            self.assertAlmostEqual(x, 1 + 3 * math.cos(0.4 + sweep), 13)
            self.assertAlmostEqual(y, 2 + 3 * math.sin(0.4 + sweep), 13)

    def test_derivative_by_differences(self):
        rnd = random.Random(1)
        pts = [(rnd.random(), rnd.random(), rnd.random()) for _ in range(8)]
        w = [rnd.uniform(.5, 2) for _ in range(8)]
        c = NurbsCurve(3, [0, 0, 0, 0, 1, 1.5, 2, 4, 6, 6, 6, 6], pts, w)
        h = 1e-6
        for t in (0.01, 0.2, 0.4, 0.77, 0.99):
            a, b, d = c._point(t - h), c._point(t + h), c._deriv(t)
            for k in range(3):
                self.assertAlmostEqual((b[k] - a[k]) / (2 * h), d[k], 7)

    def test_part_of_knot_range(self):
        # Straight line x = t on [0, 4], limited to [1, 3], unclamped there.
        c = NurbsCurve(1, [0, 0, 2, 4, 4], [(0, 0, 0), (2, 0, 0), (4, 0, 0)],
                       domain=(1, 3))
        self.assertEqual([c._point(t)[0] for t in (0, .5, 1)], [1, 2, 3])
        self.assertAlmostEqual(c._deriv(0.3)[0], 2.0, 14)

    def test_transform(self):
        c = nurbs.line((1, 2, 3), (4, 5, 6)).transformed(
            2.0, nurbs.axis_matrix(("x", "-z", "y")), (10, 0, 0))
        self.assertEqual(c._point(0.0), (12.0, -6.0, 4.0))
        self.assertEqual(c._point(1.0), (18.0, -12.0, 10.0))

    def test_bad_input(self):
        p = [(0, 0, 0), (1, 0, 0)]
        for args in ((1, [0, 0, 1], p), (1, [0, 0, 1, 0], p), (3, [0] * 6, p),
                     (1, [0, 0, 1, 1], p, [1, 0]), (1, [0, 0, 1, 1], p, [1, -1]),
                     (1, [0, 0, 1, 1], p, None, (0, 2)),
                     (1, [0, 0, 1, math.nan], p),
                     (1, [0, 0, 1, 1], [(0, 0, 0), (math.inf, 0, 0)])):
            with self.assertRaises(ValueError, msg=repr(args)):
                NurbsCurve(*args)


class Surfaces(unittest.TestCase):
    def test_cylinder(self):
        s = cylinder()
        for i in range(21):
            for j in range(5):
                x, y, z = s._point(i/20, j/4)
                self.assertAlmostEqual(math.hypot(x, y), 1.0, 14)
                self.assertAlmostEqual(z, j/2, 14)
                n = s._normal(i/20, j/4)
                for a, b in zip(n, (x, y, 0)):
                    self.assertAlmostEqual(a, b, 13)

    def test_sphere_and_pole(self):
        s = sphere_octant()
        self.assertEqual(s._point(1.0, 0.0), (0.0, 1.0, 0.0))
        for i in range(11):
            for j in range(11):
                p, n = s._point(i/10, j/10), s._normal(i/10, j/10)
                self.assertAlmostEqual(g.norm(p), 1.0, 14)
                self.assertGreater(g.dot(p, n), 1 - 1e-6 if j == 10 else 1 - 1e-12)

    def test_derivatives_by_differences(self):
        rnd, h = random.Random(5), 1e-5
        for s in (wavy(True), wavy(False), sphere_octant()):
            for _ in range(20):
                u, v = rnd.uniform(.01, .99), rnd.uniform(.01, .99)
                q, su, sv, suu, suv, svv = s._jet(u, v, 2)
                self.assertLess(g.dist(q, s._point(u, v)), 1e-14)
                self.assertEqual((su, sv), tuple(s._jet(u, v, 1)[1:]))
                for got, a, b in (
                        (su, s._point(u-h, v), s._point(u+h, v)),
                        (sv, s._point(u, v-h), s._point(u, v+h)),
                        (suu, s._derivs(u-h, v)[0], s._derivs(u+h, v)[0]),
                        (suv, s._derivs(u, v-h)[0], s._derivs(u, v+h)[0]),
                        (svv, s._derivs(u, v-h)[1], s._derivs(u, v+h)[1])):
                    size = max(1.0, g.norm(got))
                    for k in range(3):
                        self.assertLess(abs((b[k]-a[k])/(2*h) - got[k]) / size, 1e-5)

    def test_flip_and_mirror(self):
        a = cylinder()
        out = a._normal(.3, .3)
        a.flip = True
        self.assertEqual(a._normal(.3, .3), tuple(-c for c in out))
        # The mirrored surface keeps its normal on the same side of the material.
        m = cylinder().transformed(2.0, ((-1, 0, 0), (0, 1, 0), (0, 0, 1)))
        self.assertTrue(m.flip)
        p, n = m._point(.3, .3), m._normal(.3, .3)
        self.assertAlmostEqual((p[0]*n[0] + p[1]*n[1]), 2.0, 13)

    def test_iso_curves_are_edges(self):
        s = wavy()
        for t in (0.0, 0.3, 1.0):
            for q in (0.0, 0.4, 1.0):
                self.assertLess(g.dist(s.iso(u=q)._point(t), s._point(q, t)), 1e-13)
                self.assertLess(g.dist(s.iso(v=q)._point(t), s._point(t, q)), 1e-13)

    def test_public_shapes(self):
        p = sphere_octant().point([0, .5, 1], .5)
        self.assertEqual((len(p), len(p[0])), (3, 3))


class Projection(unittest.TestCase):
    def test_exact(self):
        rnd = random.Random(7)
        cyl, sph = cylinder(), sphere_octant()
        for _ in range(100):
            a, r = rnd.uniform(0.01, 1.56), rnd.choice((0.3, 0.999, 1.0, 1.001, 2, 9))
            z = rnd.uniform(-1, 3)
            _, _, q, d = cyl._project((r*math.cos(a), r*math.sin(a), z))
            end = max(-z, 0, z - 2)
            self.assertAlmostEqual(d, math.hypot(r - 1, end), 12)
            self.assertLess(g.dist(q, (math.cos(a), math.sin(a),
                                       min(2, max(0, z)))), 1e-10)
            b = rnd.uniform(0, 1.57)
            n = (math.cos(a)*math.cos(b), math.sin(a)*math.cos(b), math.sin(b))
            _, _, q, d = sph._project(tuple(r*c for c in n))
            self.assertAlmostEqual(d, abs(r - 1), 12)
            self.assertLess(g.dist(q, n), 1e-9)

    def test_against_dense_search(self):
        """Near a thin sharp edge the nearest side must win."""
        s, rnd = thin_wing(), random.Random(11)
        dense = [s._point(i/600, j/40) for i in range(601) for j in range(41)]
        for k in range(60):
            u, v = rnd.random() ** (3 if k % 2 else 1), rnd.random()
            u = 1 - u if k % 4 == 1 else u
            p, h = s._point(u, v), rnd.choice((1e-6, 1e-3, 0.05, 0.5))
            p = tuple(c + h * rnd.uniform(-1, 1) for c in p)
            best = min(g.dist(p, q) for q in dense)
            self.assertLessEqual(s._project(p)[3], best + 1e-13)

    def test_foot_is_normal(self):
        s = thin_wing()
        for u in (0.1, 0.45, 0.5, 0.55, 0.9):
            p, n = s._point(u, .4), s._normal(u, .4)
            sgn = 1 if n[0] * (p[0] - 0.7) + 9 * n[2] * p[2] > 0 else -1   # outward
            for h in (1e-5, 1e-2):
                q = tuple(a + sgn * h * b for a, b in zip(p, n))
                _, _, foot, d = s._project(q)
                self.assertAlmostEqual(d, h, 13)
                self.assertLess(g.dist(foot, p), 1e-10)


@unittest.skipUnless(nurbs._np, "numpy is not installed: array path NOT tested")
class NumpyPath(unittest.TestCase):
    def test_matches_scalar(self):
        rnd = random.Random(2)
        u = [0, 0, 1, 1, .5] + [rnd.random() for _ in range(200)]
        v = [0, 1, 0, 1, 1] + [rnd.random() for _ in range(200)]
        for s in (wavy(True), wavy(False), cylinder(), sphere_octant(), thin_wing()):
            for a, x, y in zip(s.point(u, v), u, v):
                self.assertLess(g.dist(tuple(a), s._point(x, y)), 1e-13)


if __name__ == "__main__":
    unittest.main()
