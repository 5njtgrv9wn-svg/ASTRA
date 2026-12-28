import math
import unittest

from model import checks3d as c
from model import nurbs
from model.iges import TrimmedSurface
from model.nurbs import NurbsSurface

ROOT, TIP, SPAN, SHIFT = 1.0, 0.4, 1.5, 0.75       # made up; not a real wing


def wing(swap=False, stations=((0.0, ROOT, 0.0), (SPAN, TIP, SHIFT)), dz=0.0, part=None):
    """Lens section (parabolas), straight between stations (y, chord, leading edge x).

    Goes from the lower trailing edge round the leading edge to the upper trailing edge.
    part = 0 or 1 gives only the lower or upper side.
    """
    low = [(1.0, 0.0), (0.5, -0.12), (0.0, 0.0)]
    sec = low + [(0.5, 0.12), (1.0, 0.0)]
    ku = [0, 0, 0, .5, .5, 1, 1, 1]
    if part is not None:
        sec, ku = (sec[:3], sec[2:])[part], [0, 0, 0, 1, 1, 1]
    pts = [[(e + x * k, y, z * k + dz) for y, k, e in stations] for x, z in sec]
    n = len(stations)
    kv = [0] + [i / (n - 1) for i in range(n)] + [1]
    if swap:
        return NurbsSurface(1, 2, kv, ku, [list(r) for r in zip(*pts)])
    return NurbsSurface(2, 1, ku, kv, pts)


class Trapezoid(unittest.TestCase):
    def test_exact_values(self):
        area = (ROOT + TIP) / 2 * SPAN
        mac = 2/3 * (ROOT**2 + ROOT*TIP + TIP**2) / (ROOT + TIP)
        for surfaces in (wing(), wing(swap=True), [wing(part=0), wing(part=1)]):
            w = c.Wing(surfaces)
            self.assertAlmostEqual(w.span, SPAN, 14)
            p = w.planform()
            self.assertAlmostEqual(p["area"], area, 12)
            self.assertAlmostEqual(p["mean_chord"], area / SPAN, 12)
            self.assertAlmostEqual(p["mean_aero_chord"], mac, 12)
            for f in (0.0, 0.2, 0.44, 0.99, 1.0):
                want = ROOT + (TIP - ROOT) * f
                self.assertAlmostEqual(w.chord(f * SPAN), want, 12)
                self.assertAlmostEqual(w.true_chord(f * SPAN), want, 12)
            angle, bow = w.sweep(0.1, 1.4)
            self.assertAlmostEqual(angle, math.degrees(math.atan(SHIFT / SPAN)), 10)
            self.assertLess(bow, 1e-12)
            angle, _ = w.sweep(0.1, 1.4, "trailing")
            self.assertAlmostEqual(
                angle, math.degrees(math.atan((SHIFT + TIP - ROOT) / SPAN)), 10)
        self.assertAlmostEqual(c.trapezoid_area(ROOT, TIP, SPAN), area, 15)
        self.assertAlmostEqual(c.mean_aero_chord_trapezoid(ROOT, TIP), mac, 15)

    def test_kink(self):
        w = c.Wing(wing(stations=((0, 1.2, 0), (0.5, 0.7, .2), (1.5, 0.4, .9))))
        p = w.planform(breaks=[0.5])
        self.assertAlmostEqual(p["area"], 0.95 * 0.5 + 0.55, 12)
        self.assertGreater(w.sweep(0.0, 1.5)[1], 0.02)

    def test_round_leading_edge_and_part_of_span(self):
        """Elliptic cylinder: chord 2 everywhere; leading edge inside a span of u."""
        pts, w = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0)], [1, math.sqrt(.5)] * 2 + [1]
        s = NurbsSurface(2, 1, [0, 0, 0, .5, .5, 1, 1, 1], [0, 0, 1, 1],
                         [[(z, y, .2 * -x) for y in (0, 3)] for x, z in pts],
                         [[a, a] for a in w])
        p = c.Wing(s).planform(1.0, 2.0)
        self.assertAlmostEqual(p["area"], 1.0, 12)      # x runs from 0 to 1 only

    def test_refuses(self):
        t = TrimmedSurface(wing(), None, [], [])
        for call in (lambda: c.Wing(t), lambda: c.Wing([t]),
                     lambda: c.edge_gap(t, wing(), wing().iso(v=0))):
            with self.assertRaises(TypeError):
                call()
        with self.assertRaises(ValueError):
            c.Wing(wing()).chord(SPAN * 1.01)


class Gaps(unittest.TestCase):
    def test_closed_edge(self):
        a, b = wing(part=0), wing(part=1)
        g = c.curve_gap(a.iso(u=1.0), b.iso(u=0.0))
        self.assertTrue(g.ok)
        self.assertLess(g.size, 1e-13)
        self.assertLess(c.edge_gap(a, b, a.iso(u=1.0)).size, 1e-13)

    def test_known_gap(self):
        for dz, ok in ((0.9e-7, True), (1.1e-7, False), (1e-3, False)):
            a, b = wing(part=0), wing(part=1, dz=dz)
            g = c.curve_gap(a.iso(u=1.0), b.iso(u=0.0))
            self.assertAlmostEqual(g.size, dz, 13)
            self.assertEqual(g.ok, ok)

    def test_direction_speed_and_length(self):
        a = nurbs.line((0, 0, 0), (2, 0, 0))
        b = nurbs.NurbsCurve(2, [0, 0, 0, 1, 1, 1], [(2, 0, 0), (0.3, 0, 0), (0, 0, 0)])
        self.assertLess(c.curve_gap(a, b).size, 1e-12)
        g = c.curve_gap(a, nurbs.line((0, 0, 0), (1.5, 0, 0)))
        self.assertAlmostEqual(g.size, 0.5, 9)          # one edge is shorter
        self.assertAlmostEqual(g.at[0], 2.0, 9)

    def test_bulge_between_samples(self):
        a = nurbs.line((0, 0, 0), (1, 0, 0))
        b = nurbs.NurbsCurve(1, [0, 0, .5012, .5024, .5036, 1, 1],
                             [(0, 0, 0), (.5012, 0, 0), (.5024, 0, 1e-5), (.5036, 0, 0),
                              (1, 0, 0)])
        self.assertAlmostEqual(c.curve_gap(a, b, 50).size, 1e-5, 12)


if __name__ == "__main__":
    unittest.main()
