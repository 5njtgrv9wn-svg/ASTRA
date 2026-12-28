import math
import unittest
from model import naca0012 as n
from model.spline import AirfoilSpline, maximum


def naca_points(per_surface):
    """Cosine-spaced points on the exact section, lower trailing edge to upper."""
    m = per_surface - 1
    side = []
    for i in range(per_surface):
        x = 0.5*(1.0 - math.cos(math.pi*i/m))
        side.append((x, 0.0 if i in (0, m) else n.thickness(x)))
    return [(x, -z) for x, z in side[:0:-1]] + side


def distance_to_exact(p):
    """Distance from p to the exact section: Newton on the parameter."""
    t = 0.5*(1.0 + math.copysign(math.sqrt(max(p[0], 0.0)), p[1]))
    for _ in range(30):
        q, d = n.section(t), n.slope(t)
        t += ((p[0]-q[0])*d[0] + (p[1]-q[1])*d[1])/(d[0]**2 + d[1]**2)
        t = min(1.0, max(0.0, t))
    return math.dist(p, n.section(t))


def worst_error(per_surface, samples=8000):
    s = AirfoilSpline(naca_points(per_surface))
    return max((distance_to_exact(s.section(i/samples)), s.section(i/samples)[0])
               for i in range(samples + 1))


class Spline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = naca_points(65)
        cls.s = AirfoilSpline(cls.p)

    def test_interpolates_and_ends_exact(self):
        self.assertEqual(self.s.section(0.0), self.p[0])
        self.assertEqual(self.s.section(1.0), self.p[-1])
        for t, p in zip(self.s.knots, self.p):
            self.assertLess(math.dist(self.s.section(t), p), 1e-14)

    def test_error_against_exact_formula(self):
        errors = {}
        for k in (33, 65, 129):
            errors[k], x = worst_error(k)
            print("\n  spline, %3d points per surface: largest error %.2e chord at x=%.4f"
                  % (k, errors[k], x), end="")
        print()
        self.assertLess(errors[65], 1e-5)
        self.assertLess(errors[129], errors[65]/4)

    def test_c2(self):
        for t in self.s.knots[1:-1]:
            for f, tol in ((self.s.slope, 1e-6), (self.s.second, 1e-3)):
                a, b = f(t - 1e-11), f(t + 1e-11)
                for c in (0, 1):
                    self.assertLess(abs(a[c] - b[c]), tol)

    def test_slope_matches_differences(self):
        h = 1e-6
        for t in (0.01, 0.2, 0.49, 0.5, 0.501, 0.7, 0.99):
            a, b, d = self.s.section(t-h), self.s.section(t+h), self.s.slope(t)
            for c in (0, 1):
                self.assertAlmostEqual((b[c]-a[c])/(2*h), d[c], 5)

    def test_leading_edge_and_thickness(self):
        s = self.s
        self.assertAlmostEqual(s.t_le, 0.5, 9)
        self.assertLess(math.hypot(*s.leading_edge), 1e-9)
        exact = (n.SCALE*n.A[0])**2/2
        # Curvature is second-order accurate: the error falls about 4x per doubling.
        fine = AirfoilSpline(naca_points(129)).leading_edge_radius
        e65, e129 = abs(s.leading_edge_radius/exact - 1), abs(fine/exact - 1)
        self.assertLess(e65, 0.03)
        self.assertLess(e129, e65/3)
        t, x = s.max_thickness()
        te, xe = maximum(lambda a: 2*n.thickness(a), 0.01, 0.99)
        self.assertAlmostEqual(t, te, 6)
        self.assertAlmostEqual(x, xe, 3)
        print("\n  leading-edge radius error: %.2f%% with 65 points, %.2f%% with 129"
              % (100*e65, 100*e129), end="")
        print("\n  spline, 65 points: thickness %.6f at x=%.4f, leading-edge radius %.6f"
              "\n  exact formula:     thickness %.6f at x=%.4f, leading-edge radius %.6f"
              % (t, x, s.leading_edge_radius, te, xe, exact))

    def test_convex_nose(self):
        for i in range(401):
            self.assertLess(self.s.curvature(0.4 + 0.2*i/400), 0.0)

    def test_leading_edge_between_points(self):
        p = [q for q in self.p if q != (0.0, 0.0)]
        s = AirfoilSpline(p)
        self.assertLess(s.leading_edge[0], min(q[0] for q in p))
        self.assertAlmostEqual(s.leading_edge[1], 0.0, 9)

    def test_bad_input(self):
        with self.assertRaises(ValueError):
            AirfoilSpline(self.p[:20] + self.p[19:])
        with self.assertRaises(ValueError):
            AirfoilSpline(self.p[:40])


if __name__ == "__main__":
    unittest.main()
