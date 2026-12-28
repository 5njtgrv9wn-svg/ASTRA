import math
import unittest
from model import naca0012 as n
from model.api import load


class Naca0012(unittest.TestCase):
    def setUp(self):
        self.g = load("naca0012")
        self.s = self.g.surfaces["airfoil"]

    def test_closed_and_symmetric(self):
        self.assertEqual(n.section(0.0), n.section(1.0))
        self.assertLess(abs(n.thickness(1.0)), 1e-9)
        for i in range(101):
            a, b = n.section(i/200), n.section(1 - i/200)
            self.assertAlmostEqual(a[0], b[0], 14)
            self.assertAlmostEqual(a[1], -b[1], 14)

    def test_thickness(self):
        m = max((2*n.thickness(i/10000), i/10000) for i in range(10001))
        # 12.003% of the open-edge section, divided by NASA's rescaling 1.00893
        self.assertAlmostEqual(m[0], 0.12003/1.008930411365, 4)
        self.assertAlmostEqual(m[1], 0.30, 2)

    def test_slope_matches_differences(self):
        h = 1e-6
        for t in (0.01, 0.2, 0.45, 0.499, 0.5, 0.501, 0.7, 0.99):
            a, b, d = n.section(t-h), n.section(t+h), n.slope(t)
            for c in (0, 1):
                self.assertAlmostEqual((b[c]-a[c])/(2*h), d[c], 5)

    def test_normals_point_into_air(self):
        self.assertLess(self.s.normal(0.5, 0.5)[0][0], -0.999)
        for t in (0.05, 0.3, 0.7, 0.95):
            p, m = self.s.point(t, 0.5)[0], self.s.normal(t, 0.5)[0]
            self.assertAlmostEqual(math.sqrt(sum(c*c for c in m)), 1.0, 14)
            self.assertGreater(m[2]*p[2], 0.0)

    def test_project(self):
        for t in (0.0, 0.1, 0.49, 0.5, 0.52, 0.8, 0.999):
            p, m = self.s.point(t, 0.3)[0], self.s.normal(t, 0.3)[0]
            q = [p[c] + 1e-3*m[c] for c in range(3)]
            u, v, r, d = self.s.project([q])
            self.assertAlmostEqual(d[0], 1e-3, 9)
            self.assertAlmostEqual(v[0], 0.3, 9)
            self.assertLess(max(abs(r[0][c]-p[c]) for c in range(3)), 1e-7)


if __name__ == "__main__":
    unittest.main()
