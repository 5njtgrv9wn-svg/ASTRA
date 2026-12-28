"""Our two M6 sheets against NASA's CAD patches and the dimensions on NASA's page."""
import os
import math
import random
import unittest
from model import checks3d, iges, onera_m6
from model.api import load
from model.geometry import dist, dot

MM = onera_m6.ROOT_CHORD


def inside(p, loop):
    """Point in polygon, for the trimmed patches."""
    n, hit = len(loop), False
    for i in range(n):
        (x0, y0), (x1, y1) = loop[i], loop[(i+1) % n]
        if (y0 > p[1]) != (y1 > p[1]) and p[0] < (x1-x0)*(p[1]-y0)/(y1-y0) + x0:
            hit = not hit
    return hit


def chain(curves, n=60):
    """Curves of a loop as one polygon; some are stored backwards."""
    parts = [[c._point(i/n)[:2] for i in range(n+1)] for c in curves]
    out = parts.pop(0)
    while parts:
        j, flip = min(((j, f) for j in range(len(parts)) for f in (0, 1)),
                      key=lambda a: math.dist(out[-1], parts[a[0]][-a[1]]))
        p = parts.pop(j)
        out += p[::-1] if flip else p
    return out


@unittest.skipUnless(os.path.isfile(onera_m6.PATH), "run python3 tools/fetch_data.py m6 for ONERA CAD tests")
class M6(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.g = load("onera_m6")
        cls.wing, cls.cap = cls.g.surfaces["wing"], cls.g.surfaces["wing_tip"]

    def test_nasa_dimensions(self):
        w = self.wing
        le0, le1 = w._point(0.5, 0.0), w._point(0.5, 1.0)
        te0, te1 = w._point(1.0, 0.0), w._point(1.0, 1.0)
        self.assertEqual(le0, (0.0, 0.0, 0.0))
        self.assertAlmostEqual((te0[0]-le0[0])*MM, 810.491484086, 5)
        self.assertAlmostEqual((te1[0]-le1[0])*MM, 455.914415721, 5)
        self.assertAlmostEqual(le1[1]*MM, 1196.300000084, 6)
        self.assertAlmostEqual(math.degrees(math.atan2(le1[0]-le0[0], le1[1])), 29.9990, 4)
        self.assertAlmostEqual(math.degrees(math.atan2(te1[0]-te0[0], te1[1])), 15.6918, 4)
        top = max(self.cap._point(i/2000, 0.5)[1] for i in range(2001))
        self.assertLess(abs(top*MM - 1218.535), 0.1)      # NASA's own patches give 1218.48
        area = (1 + (te1[0]-le1[0]))/2*le1[1]
        self.assertAlmostEqual(area, 1.15315, 5)

    def test_matches_nasa_patches(self):
        shapes = iges.read(onera_m6.PATH).convert(scale=1.0/MM)
        rng, worst = random.Random(1), {}
        for de, item in shapes.trimmed.items():
            t = item.shape
            loop = chain(t.outer.parameter)
            count = 0
            while count < 60:
                uv = (rng.random(), rng.random())
                if inside(uv, loop):
                    count += 1
                    p = t.base._point(*uv)
                    d = min(s._project(p)[3] for s in (self.wing, self.cap))
                    worst[de] = max(worst.get(de, 0.0), d)
        print("\nlargest distance to NASA's patches, root chords:",
              {k: "%.1e" % v for k, v in worst.items()})
        for de, limit in ((31, 1e-8), (109, 1e-8), (185, 1e-8), (261, 1e-8), (79, 1e-5),
                          (157, 1e-5), (209, 1e-5), (233, 1e-5), (53, 5e-5), (131, 5e-5)):
            self.assertLess(worst[de], limit)

    def test_closed_joined_and_on_symmetry_plane(self):
        w, c = self.wing, self.cap
        for i in range(41):
            t = i/40
            self.assertEqual(w._point(0.0, t), w._point(1.0, t))
            self.assertEqual(w._point(t, 0.0)[1], 0.0)
            for name, places in self.g.places.items():
                for s, (a, b) in places.items():
                    uv = [p + (q-p)*t for p, q in zip(a, b)]
                    self.assertLess(dist(self.g.surfaces[s]._point(*uv),
                                         self.g.edges[name]._point(t)), 1e-14)

    def test_normals_point_into_air(self):
        for i in range(1, 40):
            for j in range(1, 10):
                u, v = i/40, j/10
                if u != 0.5:
                    n = self.wing._normal(u, v)
                    self.assertGreater(n[2]*(u - 0.5), 0.0) if 0.05 < abs(u-0.5) < 0.3 else None
                self.assertGreater(self.cap._normal(u, v)[1], 0.0)
        self.assertLess(self.wing._normal(0.5, 0.5)[0], -0.8)
        # Our joint has a crease of up to 1 degree. NASA's is smooth.
        for t in (0.1, 0.4, 0.8):
            a, b = self.wing._normal(0.5 + t/2, 1.0), self.cap._normal(t, 1.0)
            self.assertGreater(dot(a, b), math.cos(math.radians(1)))


if __name__ == "__main__":
    unittest.main()
