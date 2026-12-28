"""Measurements of wings, for comparison with published values (PLAN.md 5.2 axes).

x downstream, y along the span, z up. A wing is one surface or several untrimmed
surfaces (upper, lower, tip); results are for that side of the airplane only.

"area" is the area of the shadow on the x-y plane between the two stations asked for.
A published reference area can follow another definition (extended to the centre line,
or a trapezoid without the kink at the trailing edge), so read the definition first:
trapezoid_area and mean_aero_chord_trapezoid cover the common one.
"""
import math

from model.geometry import dist

GAP_LIMIT = 1e-7
_GOLD = (math.sqrt(5.0) - 1.0) / 2.0


def _minimise(f, a, b, tol=1e-12):
    """Golden section on [a, b], end points included. Returns (f, t)."""
    best = min((f(a), a), (f(b), b))
    c, d = b - _GOLD * (b - a), a + _GOLD * (b - a)
    fc, fd = f(c), f(d)
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - _GOLD * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + _GOLD * (b - a)
            fd = f(d)
    return min(best, (fc, c), (fd, d))


def _root(f, a, fa, b, fb):
    """Illinois false position; fa and fb have opposite signs or one is zero."""
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    for _ in range(100):
        t = b - fb * (b - a) / (fb - fa)
        ft = f(t)
        if ft == 0.0 or abs(b - a) < 1e-15:
            return t
        if (ft < 0.0) != (fb < 0.0):
            a, fa = b, fb
        else:
            fa *= 0.5
        if abs(t - b) < 1e-16:
            return t
        b, fb = t, ft
    return b


class _Side:
    """One surface with the parameter that runs along the span called s, the other t."""

    def __init__(self, surface, nt, ns):
        if getattr(surface, "trimmed", False):
            raise TypeError("trimmed surface: measure the trimmed shape, not its base")
        p = surface._point
        grid = [(i/8, j/8) for i in range(9) for j in range(9)]
        y = {g: p(*g)[1] for g in grid}
        along_u = sum(abs(y[i/8, j/8] - y[i/8 - 1/8, j/8])
                      for i in range(1, 9) for j in range(9))
        along_v = sum(abs(y[i/8, j/8] - y[i/8, j/8 - 1/8])
                      for i in range(9) for j in range(1, 9))
        self.at = p if along_v >= along_u else (lambda t, s: p(s, t))
        ax = [getattr(surface, k, None) for k in ("au", "av")]
        if along_v < along_u:
            ax.reverse()
        self.t = ax[0].seeds(nt) if ax[0] else [i/nt for i in range(nt + 1)]
        self.s = ax[1].seeds(ns) if ax[1] else [i/ns for i in range(ns + 1)]
        self.y = [[self.at(t, s)[1] for s in self.s] for t in self.t]
        # Stations this close to a sample count as on it (rounding at root and tip).
        self.tol = 1e-13 * max(abs(v) for r in self.y for v in r)

    def crossings(self, t, y, row=None):
        """Points of the line t = constant at span station y."""
        row = row or [self.at(t, s)[1] for s in self.s]
        out = []
        for i in range(len(row) - 1):
            a, b = row[i] - y, row[i + 1] - y
            a = 0.0 if abs(a) <= self.tol else a
            b = 0.0 if abs(b) <= self.tol else b
            if a == b == 0.0:                 # the line lies in the station plane
                out += [self.at(t, self.s[i]), self.at(t, self.s[i + 1])]
            elif a == 0.0 or b == 0.0 or (a < 0.0) != (b < 0.0):
                s = _root(lambda s: self.at(t, s)[1] - y,
                          self.s[i], a, self.s[i + 1], b)
                out.append(self.at(t, s))
        return out

    def extremes(self, y):
        """Points of least and greatest x of the section at y, or None."""
        found = []
        rows = [self.crossings(t, y, r) for t, r in zip(self.t, self.y)]
        for sign in (1.0, -1.0):
            vals = [min((sign * p[0] for p in r), default=math.inf) for r in rows]
            i = min(range(len(vals)), key=vals.__getitem__)
            if vals[i] == math.inf:
                return None

            def f(t):
                return min((sign * p[0] for p in self.crossings(t, y)), default=math.inf)
            a, b = self.t[max(i - 1, 0)], self.t[min(i + 1, len(self.t) - 1)]
            best, t = _minimise(f, a, b, 1e-10)
            pts = self.crossings(t, y) if best < vals[i] else rows[i]
            found.append(min(pts, key=lambda p: sign * p[0]))
        return found

    def limit(self, sign):
        """Least of sign * y over the surface."""
        vals = [(sign * v, i, j) for i, r in enumerate(self.y) for j, v in enumerate(r)]
        best, i, j = min(vals)
        t, s = self.t[i], self.s[j]
        ta, tb = self.t[max(i-1, 0)], self.t[min(i+1, len(self.t)-1)]
        sa, sb = self.s[max(j-1, 0)], self.s[min(j+1, len(self.s)-1)]
        for _ in range(20):
            v, s = min((best, s), _minimise(lambda q: sign * self.at(t, q)[1], sa, sb))
            v, t = min((v, t), _minimise(lambda q: sign * self.at(q, s)[1], ta, tb))
            if best - v <= 1e-15 * abs(best):
                break
            best = v
        return sign * min(best, v)


class Wing:
    """Measurements of one wing (one side), given as its untrimmed surfaces."""

    def __init__(self, surfaces, chordwise=60, spanwise=16):
        if hasattr(surfaces, "_point") or getattr(surfaces, "trimmed", False):
            surfaces = [surfaces]
        self._sides = [_Side(s, chordwise, spanwise) for s in surfaces]
        self.y_min = min(s.limit(1.0) for s in self._sides)
        self.y_max = max(s.limit(-1.0) for s in self._sides)
        self.span = self.y_max - self.y_min       # of this side: the semispan if y_min=0
        self._cache = {}

    def edges(self, y):
        """(leading edge point, trailing edge point): least and greatest x at y."""
        if y not in self._cache:
            if not self.y_min <= y <= self.y_max:
                raise ValueError("station y=%r is outside %r..%r"
                                 % (y, self.y_min, self.y_max))
            found = [e for e in (s.extremes(y) for s in self._sides) if e]
            if not found:
                raise ValueError("no section at y=%r" % y)
            self._cache[y] = (min((e[0] for e in found), key=lambda p: p[0]),
                              max((e[1] for e in found), key=lambda p: p[0]))
        return self._cache[y]

    def chord(self, y):
        """Chord seen from above (difference in x). Twist is not included."""
        a, b = self.edges(y)
        return b[0] - a[0]

    def true_chord(self, y):
        """Straight distance between the leading and trailing edge points of edges(y).
        On a twisted, rounded section this is close to, not exactly, the design chord."""
        return dist(*self.edges(y))

    def _integrals(self, breaks, panels):
        """Integrals of chord and chord squared, 5-point Gauss on every panel."""
        a = math.sqrt(5 - 2 * math.sqrt(10 / 7)) / 3
        b = math.sqrt(5 + 2 * math.sqrt(10 / 7)) / 3
        wa, wb = (322 + 13 * math.sqrt(70)) / 900, (322 - 13 * math.sqrt(70)) / 900
        rule = ((0.0, 128/225), (a, wa), (-a, wa), (b, wb), (-b, wb))
        s1 = s2 = 0.0
        for lo, hi in zip(breaks, breaks[1:]):
            h = (hi - lo) / panels / 2
            for k in range(panels):
                m = lo + (2 * k + 1) * h
                for x, w in rule:
                    c = self.chord(m + h * x)
                    s1 += w * h * c
                    s2 += w * h * c * c
        return s1, s2

    def planform(self, y0=None, y1=None, breaks=(), panels=4):
        """Dict with area, mean_chord (area / span) and mean_aero_chord
        (integral of chord squared / area) from y0 to y1. Give the y of every kink in
        the outline in breaks: the integration is only accurate on smooth pieces."""
        y0 = self.y_min if y0 is None else y0
        y1 = self.y_max if y1 is None else y1
        if not y0 < y1:
            raise ValueError("empty span range")
        cuts = [y0] + sorted(b for b in breaks if y0 < b < y1) + [y1]
        s1, s2 = self._integrals(cuts, panels)
        return {"area": s1, "mean_chord": s1 / (y1 - y0), "mean_aero_chord": s2 / s1,
                "y0": y0, "y1": y1}

    def sweep(self, y0, y1, edge="leading"):
        """(degrees, bow): sweep of the edge seen from above between two stations, and
        the largest x distance of the edge from that straight line (sampled)."""
        k = {"leading": 0, "trailing": 1}[edge]
        a, b = self.edges(y0)[k], self.edges(y1)[k]
        slope = (b[0] - a[0]) / (y1 - y0)
        bow = max(abs(self.edges(y0 + (y1 - y0) * i / 8)[k][0]
                      - a[0] - slope * (y1 - y0) * i / 8) for i in range(1, 8))
        return math.degrees(math.atan(slope)), bow


def trapezoid_area(root_chord, tip_chord, semispan):
    """Area of one side."""
    return 0.5 * (root_chord + tip_chord) * semispan


def mean_aero_chord_trapezoid(root_chord, tip_chord):
    r, t = root_chord, tip_chord
    return 2.0 / 3.0 * (r * r + r * t + t * t) / (r + t)


# --- gaps

class Gap:
    """size: largest gap found; at: where; ok: within the limit; samples: points used."""
    def __init__(self, size, at, limit, samples):
        self.size, self.at, self.limit, self.samples = size, at, limit, samples
        self.ok = size <= limit

    def __repr__(self):
        return "Gap(%.3g at %r, limit %g, %s)" % (self.size, self.at, self.limit,
                                                  "ok" if self.ok else "TOO LARGE")


class _Near:
    """Distance from a point to a curve."""
    def __init__(self, curve, n):
        ax = getattr(curve, "axis", None)
        self.t = ax.seeds(n) if ax else [i/n for i in range(n + 1)]
        self.p, self.q = curve._point, [curve._point(t) for t in self.t]

    def __call__(self, x):
        d = [dist(q, x) for q in self.q]
        # Refine at every local minimum that could still win.
        step = max(dist(a, b) for a, b in zip(self.q, self.q[1:]))
        low, last = min(d), len(d) - 1
        best = low
        for i, v in enumerate(d):
            if v <= low + step and (i == 0 or v <= d[i-1]) and (i == last or v <= d[i+1]):
                best = min(best, _minimise(lambda t: dist(self.p(t), x),
                                           self.t[max(i-1, 0)], self.t[min(i+1, last)],
                                           1e-14)[0])
        return best


def curve_gap(a, b, samples=200, limit=GAP_LIMIT):
    """Largest distance from any point of one curve to the other curve, both ways.
    Direction and parameter speed of the curves do not matter."""
    worst, at, used = -1.0, None, 0
    for c, other in ((a, b), (b, a)):
        near = _Near(other, samples)
        ts = _Near(c, samples).t
        gaps = [near(c._point(t)) for t in ts]
        used += len(ts)
        i = max(range(len(gaps)), key=gaps.__getitem__)
        v, t = _minimise(lambda t: -near(c._point(t)),
                         ts[max(i-1, 0)], ts[min(i+1, len(ts)-1)], 1e-6)
        v, t = max((-v, t), (gaps[i], ts[i]))
        if v > worst:
            worst, at = v, c._point(t)
    return Gap(worst, at, limit, used)


def edge_gap(surface_a, surface_b, edge, samples=200, limit=GAP_LIMIT):
    """Largest distance from points of a shared edge curve to either surface.

    Use curve_gap on the two boundary curves when each surface has its own: this
    one cannot see a surface that extends beyond the edge."""
    for s in (surface_a, surface_b):
        if getattr(s, "trimmed", False):
            raise TypeError("trimmed surface: compare its trimming curves instead")
    worst, at = -1.0, None
    ts = _Near(edge, samples).t
    for t in ts:
        p = edge._point(t)
        for s in (surface_a, surface_b):
            d = s._project(p)[3]
            if d > worst:
                worst, at = d, p
    return Gap(worst, at, limit, len(ts))
