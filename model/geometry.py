"""Shared geometry classes (PLAN.md section 5.3). All arithmetic is double precision.

Subclasses implement scalar, pure-Python hooks, so the package works without numpy.
Public methods accept one parameter value or a sequence. They return float64 numpy
arrays when numpy is installed, and lists of tuples when it is not.
"""
import math

try:
    import numpy as _np
except ImportError:
    _np = None


def pack(rows):
    return _np.array(rows, dtype=_np.float64) if _np is not None else rows


def as_list(t):
    try:
        return [float(a) for a in t]
    except TypeError:
        return [float(t)]


def pair(u, v):
    u, v = as_list(u), as_list(v)
    if len(u) == 1:
        u = u * len(v)
    if len(v) == 1:
        v = v * len(u)
    if len(u) != len(v):
        raise ValueError("u and v differ in length")
    return u, v


def sub(a, b): return (a[0]-b[0], a[1]-b[1], a[2]-b[2])
def dot(a, b): return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]
def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])
def norm(a): return math.sqrt(dot(a, a))
def dist(a, b): return norm(sub(a, b))
def clamp(t): return min(1.0, max(0.0, t))


class Curve:
    """Parametric curve, t in [0, 1]. Implement _point(t)."""
    def _point(self, t):
        raise NotImplementedError

    def point(self, t):
        return pack([self._point(a) for a in as_list(t)])


class Surface:
    """Parametric surface, u and v in [0, 1].

    Implement _point(u, v) and _derivs(u, v) -> (dS/du, dS/dv).
    flip=True reverses the normal; it must point into the air.
    """
    flip = False
    seeds = (48, 12)      # sampling used to start project()

    def _point(self, u, v):
        raise NotImplementedError

    def _derivs(self, u, v):
        raise NotImplementedError

    def _normal(self, u, v):
        # At a collapsed edge the cross product vanishes: step inside.
        for eps in (0.0, 1e-9, 1e-7, 1e-5, 1e-3):
            a = u + eps * (0.5 - u)
            b = v + eps * (0.5 - v)
            su, sv = self._derivs(a, b)
            n = cross(su, sv)
            m = norm(n)
            if m > 1e-12 * max(dot(su, su), dot(sv, sv), 1e-300):
                s = -1.0 / m if self.flip else 1.0 / m
                return (n[0]*s, n[1]*s, n[2]*s)
        raise ValueError("no normal at u=%r v=%r" % (u, v))

    def _seed_points(self):
        if not hasattr(self, "_seed_cache"):
            nu, nv = self.seeds
            self._seed_cache = [
                (i/nu, j/nv, self._point(i/nu, j/nv))
                for i in range(nu+1) for j in range(nv+1)]
        return self._seed_cache

    def _refine(self, p, u, v, iters=60):
        """Bounded Gauss-Newton with step halving; never increases the distance."""
        q = self._point(u, v)
        d2 = dot(sub(q, p), sub(q, p))
        for _ in range(iters):
            su, sv = self._derivs(u, v)
            r = sub(p, q)
            a, b, c = dot(su, su), dot(su, sv), dot(sv, sv)
            f, g = dot(su, r), dot(sv, r)
            # Parameters held at a bound that the step would leave are frozen.
            fu = (u <= 0.0 and f < 0) or (u >= 1.0 and f > 0) or a == 0.0
            fv = (v <= 0.0 and g < 0) or (v >= 1.0 and g > 0) or c == 0.0
            if fu and fv:
                break
            det = a*c - b*b
            if fu:
                du, dv = 0.0, g/c
            elif fv or det <= 1e-14*a*c:
                du, dv = f/a, 0.0
            else:
                du, dv = (f*c - g*b)/det, (g*a - f*b)/det
            step, moved = 1.0, False
            while step > 1e-10:
                un, vn = clamp(u + step*du), clamp(v + step*dv)
                qn = self._point(un, vn)
                dn = dot(sub(qn, p), sub(qn, p))
                if dn < d2:
                    moved = abs(un-u) + abs(vn-v) > 1e-16
                    u, v, q, d2 = un, vn, qn, dn
                    break
                step *= 0.5
            if not moved:
                break
        return u, v, q, math.sqrt(d2)

    def _project(self, p):
        near = sorted(self._seed_points(),
                      key=lambda s: dot(sub(s[2], p), sub(s[2], p)))[:4]
        return min((self._refine(p, u, v) for u, v, _ in near), key=lambda r: r[3])

    def point(self, u, v):
        return pack([self._point(a, b) for a, b in zip(*pair(u, v))])

    def normal(self, u, v):
        return pack([self._normal(a, b) for a, b in zip(*pair(u, v))])

    def project(self, xyz):
        """Nearest point. Returns u, v, points, distances (one entry per input point)."""
        rows = list(xyz)
        if rows and not hasattr(rows[0], "__len__"):
            rows = [rows]
        res = [self._project(tuple(float(c) for c in p)) for p in rows]
        return (pack([r[0] for r in res]), pack([r[1] for r in res]),
                pack([r[2] for r in res]), pack([r[3] for r in res]))


class ExtrudedAirfoil(Surface):
    """2-D section swept from y=0 to y=1. u is the section parameter, v is y.

    section(t) -> (x, z) and slope(t) -> (dx/dt, dz/dt), going from the lower
    trailing edge (t=0) round the leading edge to the upper trailing edge (t=1).
    """
    seeds = (200, 1)

    def __init__(self, section, slope):
        self._section, self._slope = section, slope

    def _point(self, u, v):
        x, z = self._section(u)
        return (x, v, z)

    def _derivs(self, u, v):
        dx, dz = self._slope(u)
        return (dx, 0.0, dz), (0.0, 1.0, 0.0)     # cross product points into the air


class SectionCurve(Curve):
    def __init__(self, section, y=0.0):
        self._section, self._y = section, y

    def _point(self, t):
        x, z = self._section(t)
        return (x, self._y, z)


class Line(Curve):
    def __init__(self, a, b):
        self.a, self.b = a, b

    def _point(self, t):
        return tuple(p*(1.0-t) + q*t for p, q in zip(self.a, self.b))


class Geometry:
    """curves, surfaces and edges are dicts by name; info holds sources and dimensions."""
    def __init__(self, name, curves, surfaces, edges, info):
        self.name, self.curves, self.surfaces = name, curves, surfaces
        self.edges, self.info = edges, info
