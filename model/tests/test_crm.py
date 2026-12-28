"""CRM: distance to NASA's patches, outward normals, dimensions. Skipped without the download."""
import math
import os
import random
import unittest
from model import crm
from model.api import load
from model.geometry import dist, dot, sub

HAVE = all(os.path.isfile(os.path.join(crm.FOLDER, f[0])) for f in crm.FILES.values())
IN = crm.CHORD


def off(sheet, p, corners):
    """Distance from p to the sheet; also searches beside the trailing edge, where the
    projection may settle on the other side of the thin edge."""
    d = sheet._project(p)[3]
    if d > 1e-6:
        q = min((dist(sheet._point(u, i/200), p), u, i/200) for u in corners for i in range(201))
        d = min(d, sheet._refine(p, q[1], q[2])[3])
    return d


@unittest.skipUnless(HAVE, "NASA's CRM files are not downloaded")
class Crm(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = load("crm_wbt")

    def check(self, patches, sheet, tip, limits, skip=0.0):
        r = random.Random(5)
        for name, s in patches.items():
            t = self.g.surfaces[tip if "tip" in name else sheet]
            d = []
            for i in range(150):
                u, v = r.random(), skip + (1.0-skip)*r.random()
                if i % 3:                     # more points at the nose and the trailing edge
                    u = u**4 if i % 3 == 1 else 1.0 - u**4
                d.append(off(t, s._point(u, v), (0.0, 0.002, 0.998, 1.0)))
            d.sort()
            self.assertLess(d[75], limits[0], name)
            self.assertLess(d[-1], limits[1], name)

    def test_wing_is_nasas(self):
        self.check(self.g.info["nasa_wing"], "wing", "wing_tip", (2e-7, 5e-6))

    def test_tail_is_nasas(self):
        t = self.g.info["nasa_tail"]
        # NASA's tail patches start inside the body; its cap misses its own tail by 2.2e-5.
        self.check({k: s for k, s in t.items() if "tip" not in k}, "tail", None, (2e-7, 5e-6), 0.18)
        self.check({k: s for k, s in t.items() if "tip" in k}, None, "tail_tip", (2e-7, 3e-5))

    def test_body_lines(self):
        s, e = self.g.surfaces, self.g.edges
        for i in range(101):
            self.assertEqual(e["body_top"]._point(i/100)[1], 0.0)
            self.assertEqual(e["body_bottom"]._point(i/100)[1], 0.0)
            self.assertLess(s["fuselage_tail"]._project(e["tail_body"]._point(i/100))[3], 1.5e-6)
            # NASA's fairing rounds off the corners of the thick trailing edge.
            self.assertLess(s["fuselage_fairing"]._project(e["wing_body"]._point(i/100))[3], 3e-5)

    def test_normals_point_into_the_air(self):
        s = self.g.surfaces
        for n in ("wing", "tail"):
            for v in (0.05, 0.5, 0.95):
                self.assertLess(s[n]._normal(0.25, v)[2], -0.8)
                self.assertGreater(s[n]._normal(0.75, v)[2], 0.8)
                self.assertLess(s[n]._normal(0.5, v)[0], -0.5)
                self.assertGreater(s[n+"_te"]._normal(0.5, v)[0], 0.5)
            self.assertGreater(s[n+"_tip"]._normal(0.5, 0.5)[1], 0.8)
            self.assertGreater(s[n+"_tip_te"]._normal(0.5, 0.5)[0], 0.5)
        for n in self.g.groups["fuselage"]:
            for u in (0.2, 0.5, 0.8):
                for v in (0.2, 0.5, 0.8):
                    p = s[n]._point(u, v)
                    axis = (p[0], 0.0, 220/IN if p[0] < 1720/IN else 220/IN + (p[0]-1720/IN)*0.058)
                    self.assertGreater(dot(s[n]._normal(u, v), sub(p, axis)), 0.0, (n, u, v))

    def test_dimensions(self):
        w, e = self.g.surfaces["wing"], self.g.edges
        le, te = e["leading_edge"], e["trailing_edge_upper"]
        self.assertLess(abs(le._point(1)[1]*IN - 2313.5/2), 0.01)      # half span
        def at(c, y):
            lo, hi = 0.0, 1.0
            for _ in range(50):
                m = 0.5*(lo+hi)
                lo, hi = (m, hi) if c._point(m)[1]*IN < y else (lo, m)
            return c._point(lo)
        # Quarter-chord sweep outboard of the kink: 35 degrees.
        q = [[a + 0.25*(b-a) for a, b in zip(at(le, y), at(te, y))] for y in (500.0, 1100.0)]
        sweep = math.degrees(math.atan2(q[1][0]-q[0][0], q[1][1]-q[0][1]))
        self.assertLess(abs(sweep - 35.0), 0.15)
        self.assertLess(abs(w._point(0.5, 1)[0] - le._point(1)[0]), 1e-12)


if __name__ == "__main__":
    unittest.main()
