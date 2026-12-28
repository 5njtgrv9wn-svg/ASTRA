"""C2 cubic spline through ordered 2-D airfoil points, parametrised by chord length.

Points run from the lower trailing edge round the leading edge to the upper
trailing edge. t = (chord length so far) / (total chord length).
End condition: not-a-knot (third derivative continuous at the second and the
second-last point), so nothing is assumed about curvature at the trailing edge.
"""
import math
from bisect import bisect_right


def _second_derivatives(s, y):
    n = len(s) - 1
    h = [s[i+1] - s[i] for i in range(n)]
    d = [(y[i+1] - y[i])/h[i] for i in range(n)]
    lo = [0.0] + [h[i-1] for i in range(1, n)]
    di = [0.0] + [2.0*(h[i-1] + h[i]) for i in range(1, n)]
    up = [0.0] + [h[i] for i in range(1, n)]
    r = [0.0] + [6.0*(d[i] - d[i-1]) for i in range(1, n)]
    # Not-a-knot: M0 = (1+a) M1 - a M2 and Mn = (1+b) M(n-1) - b M(n-2).
    a, b = h[0]/h[1], h[-1]/h[-2]
    di[1] += lo[1]*(1.0 + a)
    up[1] -= lo[1]*a
    di[n-1] += up[n-1]*(1.0 + b)
    lo[n-1] -= up[n-1]*b
    for i in range(2, n):
        w = lo[i]/di[i-1]
        di[i] -= w*up[i-1]
        r[i] -= w*r[i-1]
    m = [0.0]*(n + 1)
    m[n-1] = r[n-1]/di[n-1]
    for i in range(n-2, 0, -1):
        m[i] = (r[i] - up[i]*m[i+1])/di[i]
    m[0] = (1.0 + a)*m[1] - a*m[2]
    m[n] = (1.0 + b)*m[n-1] - b*m[n-2]
    return m


class AirfoilSpline:
    def __init__(self, points):
        p = [(float(x), float(z)) for x, z in points]
        if len(p) < 5:
            raise ValueError("an airfoil spline needs at least 5 points")
        if not all(math.isfinite(c) for q in p for c in q):
            raise ValueError("airfoil points must be finite numbers")
        s = [0.0]
        for i in range(1, len(p)):
            step = math.hypot(p[i][0]-p[i-1][0], p[i][1]-p[i-1][1])
            if step == 0.0:
                raise ValueError("points %d and %d are identical" % (i-1, i))
            s.append(s[-1] + step)
        self.points, self._s, self.length = p, s, s[-1]
        self.knots = [a/s[-1] for a in s]
        self._x = [q[0] for q in p]
        self._z = [q[1] for q in p]
        self._mx = _second_derivatives(s, self._x)
        self._mz = _second_derivatives(s, self._z)
        self.t_le = self._find_leading_edge()
        self.leading_edge = self.section(self.t_le)

    def _segment(self, t):
        a = min(1.0, max(0.0, t))*self.length
        i = min(max(bisect_right(self._s, a) - 1, 0), len(self._s) - 2)
        h = self._s[i+1] - self._s[i]
        return i, h, (a - self._s[i])/h

    def section(self, t):
        """(x, z) at t. The two end points are returned exactly."""
        if t <= 0.0:
            return self.points[0]
        if t >= 1.0:
            return self.points[-1]
        i, h, b = self._segment(t)
        a = 1.0 - b
        ca, cb = (a*a*a - a)*h*h/6.0, (b*b*b - b)*h*h/6.0
        return tuple(a*y[i] + b*y[i+1] + ca*m[i] + cb*m[i+1]
                     for y, m in ((self._x, self._mx), (self._z, self._mz)))

    def slope(self, t):
        """(dx/dt, dz/dt)."""
        i, h, b = self._segment(t)
        a = 1.0 - b
        return tuple(self.length*((y[i+1] - y[i])/h
                                  + h*((3*b*b - 1)*m[i+1] - (3*a*a - 1)*m[i])/6.0)
                     for y, m in ((self._x, self._mx), (self._z, self._mz)))

    def second(self, t):
        """(d2x/dt2, d2z/dt2); continuous and piecewise linear."""
        i, _, b = self._segment(t)
        return tuple(self.length**2*((1.0 - b)*m[i] + b*m[i+1])
                     for m in (self._mx, self._mz))

    def bspline(self):
        """The same curve as a cubic B-spline: (knots, control points), triple inner knots."""
        k, p = self.knots, self.points
        knots, pts = [0.0]*4, [p[0]]
        d = [self.slope(t) for t in k]
        for i in range(len(k) - 1):
            h = (k[i+1] - k[i])/3.0
            pts += [tuple(p[i][c] + h*d[i][c] for c in (0, 1)),
                    tuple(p[i+1][c] - h*d[i+1][c] for c in (0, 1)), p[i+1]]
            knots += [k[i+1]]*3
        return knots + [1.0], pts

    def curvature(self, t):
        """Signed; negative where the outline is convex, as at the leading edge."""
        dx, dz = self.slope(t)
        ax, az = self.second(t)
        return (dx*az - dz*ax)/math.hypot(dx, dz)**3

    def _find_leading_edge(self):
        k = min(range(len(self._x)), key=self._x.__getitem__)
        if k in (0, len(self._x) - 1):
            raise ValueError("smallest x is at an end; points must run from the lower "
                             "trailing edge round the leading edge to the upper one")
        lo, hi = self.knots[k-1], self.knots[k+1]
        if self.slope(lo)[0] >= 0.0 or self.slope(hi)[0] <= 0.0:
            raise ValueError("x is not smooth around the leading edge")
        return self._bisect(lambda t: self.slope(t)[0], lo, hi)

    @staticmethod
    def _bisect(f, lo, hi):
        """Root of f, which is negative at lo and positive at hi."""
        for _ in range(200):
            mid = 0.5*(lo + hi)
            if mid <= lo or mid >= hi:
                break
            if f(mid) < 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5*(lo + hi)

    @property
    def leading_edge_radius(self):
        return 1.0/abs(self.curvature(self.t_le))

    def surfaces_at(self, x):
        """(lower z, upper z) at x, for sections where x is monotone on each side."""
        lower = self._bisect(lambda t: x - self.section(t)[0], 0.0, self.t_le)
        upper = self._bisect(lambda t: self.section(t)[0] - x, self.t_le, 1.0)
        return self.section(lower)[1], self.section(upper)[1]

    def thickness(self, x):
        """Thickness measured in z."""
        lower, upper = self.surfaces_at(x)
        return upper - lower

    def max_thickness(self):
        """(thickness, x) of the thickest place, measured in z."""
        a = self.leading_edge[0]
        c = min(self.points[0][0], self.points[-1][0]) - a
        return maximum(self.thickness, a + 0.001*c, a + 0.999*c)


def maximum(f, lo, hi, samples=100):
    """(largest f, where): sampling, then golden-section search."""
    step = (hi - lo)/samples
    k = max(range(samples + 1), key=lambda i: f(lo + i*step))
    a, b = lo + max(k-1, 0)*step, lo + min(k+1, samples)*step
    g = (math.sqrt(5.0) - 1.0)/2.0
    for _ in range(45):
        c, d = b - g*(b-a), a + g*(b-a)
        if f(c) > f(d):
            b = d
        else:
            a = c
    x = 0.5*(a + b)
    return f(x), x
