"""Rational B-spline (NURBS) curves and surfaces for the shared geometry classes.

Parameters are mapped to [0, 1] from the curve's or surface's own knot range.
Everything runs in pure Python. NurbsSurface.point() also has a numpy path, used only
when numpy imports: see the warning on _point_numpy.
"""
import math
from bisect import bisect_left, bisect_right

from model import geometry as _g
from model.geometry import Curve, Surface, clamp, cross, dot

_np = _g._np
MAX_DEGREE = 30


class _Axis:
    """Knot vector of one parameter: span search, basis functions, [0,1] mapping."""

    def __init__(self, degree, knots, count, domain=None):
        p = int(degree)
        k = [float(a) for a in knots]
        if p != degree or not 1 <= p <= MAX_DEGREE:
            raise ValueError("degree %r is outside 1..%d" % (degree, MAX_DEGREE))
        if count < p + 1:
            raise ValueError("%d control points are too few for degree %d" % (count, p))
        if len(k) != count + p + 1:
            raise ValueError("%d knots given, %d needed" % (len(k), count + p + 1))
        if not all(math.isfinite(a) for a in k):
            raise ValueError("a knot is not finite")
        if any(b < a for a, b in zip(k, k[1:])):
            raise ValueError("knots decrease")
        lo, hi = (k[p], k[count]) if domain is None else map(float, domain)
        # Files print the range and the knots separately: absorb a rounding difference.
        tol = 1e-9 * (k[count] - k[p])
        if not (lo < hi and lo >= k[p] - tol and hi <= k[count] + tol):
            raise ValueError("parameter range %r..%r is outside the knots" % (lo, hi))
        lo = k[p] if abs(lo - k[p]) <= tol else lo
        hi = k[count] if abs(hi - k[count]) <= tol else hi
        run = 1
        for a, b in zip(k, k[1:]):
            run = run + 1 if a == b else 1
            if run > p and lo < b < hi:
                raise ValueError("knot %r repeats %d times: the shape may be broken "
                                 "there" % (b, run))
        self.p, self.k, self.n, self.lo, self.hi = p, k, count, lo, hi
        self.width = hi - lo

    def native(self, s):
        return self.hi if s >= 1.0 else self.lo + s * self.width

    def unit(self, t):
        return (t - self.lo) / self.width

    def starts_clamped(self):
        return self.k[1] == self.k[self.p] == self.lo

    def ends_clamped(self):
        return self.k[self.n] == self.k[self.n + self.p - 1] == self.hi

    def span(self, t):
        # At the upper end use the span to the left, elsewhere the one to the right.
        find = bisect_left if t >= self.hi else bisect_right
        return find(self.k, t, self.p + 1, self.n) - 1

    def basis(self, s, order=0):
        """First control point index, then values and derivatives by s (not by knot)."""
        t, k, p = self.native(s), self.k, self.p
        i = self.span(t)
        vals = [1.0]
        low = low2 = None
        for j in range(1, p + 1):
            low2, low = low, vals
            vals, saved, a = [], 0.0, i + 1 - j
            for r in range(j):
                left, right, c = k[a + r], k[i + 1 + r], low[r]
                h = right - left
                vals.append(saved + c * ((right - t) / h))
                saved = c * ((t - left) / h)
            vals.append(saved)
        if order == 0:
            return i - p, vals
        w = self.width
        d1 = self._raise(low, i, p, w)
        if order == 1:
            return i - p, vals, d1
        d2 = ([0.0] * (p + 1) if p < 2 else
              self._raise(self._raise(low2, i, p - 1, w), i, p, w))
        return i - p, vals, d1, d2

    def _raise(self, c, i, j, w):
        """Derivative of degree-j basis functions from values of degree j-1."""
        k, out, a = self.k, [0.0] * (j + 1), i + 1 - j
        for r in range(j):
            q = j * w * c[r] / (k[i + 1 + r] - k[a + r])
            out[r] -= q
            out[r + 1] += q
        return out

    def seeds(self, least):
        """Parameters in [0,1] that follow the knots, so clustered spans are sampled."""
        inner = sorted({a for a in self.k if self.lo < a < self.hi})
        ends = [self.lo] + inner + [self.hi]
        m = max(self.p + 1 if self.p > 1 else 2, math.ceil(least / (len(ends) - 1)))
        out = [self.unit(a + (b - a) * q / m)
               for a, b in zip(ends, ends[1:]) for q in range(m)]
        return out + [1.0]


def _check_point(p):
    q = tuple(float(c) for c in p)
    if len(q) != 3 or not all(math.isfinite(c) for c in q):
        raise ValueError("bad control point %r" % (p,))
    return q


def _check_weights(w):
    w = [float(a) for a in w]
    if not all(math.isfinite(a) and a > 0.0 for a in w):
        raise ValueError("weights must be finite and positive")
    return w


def axis_matrix(axes):
    """Matrix from three signed axis names: ("x", "-z", "y") means new y = -old z."""
    rows = []
    for a in axes:
        row = [0.0, 0.0, 0.0]
        row["xyz".index(a.lstrip("+-"))] = -1.0 if a.startswith("-") else 1.0
        rows.append(tuple(row))
    if len(rows) != 3 or abs(determinant(rows)) != 1.0:
        raise ValueError("axes must name x, y and z once each: %r" % (axes,))
    return tuple(rows)


def determinant(m):
    return dot(m[0], cross(m[1], m[2]))


def _mapper(scale, matrix, offset):
    m = matrix or ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    s = float(scale)
    det = determinant(m) * s
    if not math.isfinite(det) or det == 0.0:
        raise ValueError("transform is singular")
    return (lambda p: tuple(s * dot(r, p) + o for r, o in zip(m, offset))), det < 0.0


class NurbsCurve(Curve):
    def __init__(self, degree, knots, points, weights=None, domain=None):
        self.points = [_check_point(p) for p in points]
        n = len(self.points)
        self.weights = _check_weights(weights if weights is not None else [1.0] * n)
        if len(self.weights) != n:
            raise ValueError("%d weights for %d points" % (len(self.weights), n))
        self.axis = _Axis(degree, knots, n, domain)
        self.rational = any(w != self.weights[0] for w in self.weights)
        self._ends = {}
        if self.axis.starts_clamped():
            self._ends[0.0] = self.points[0]
        if self.axis.ends_clamped():
            self._ends[1.0] = self.points[-1]

    def _sums(self, i, coef):
        x = y = z = w = 0.0
        j = i + len(coef)
        for c, (a, b, d), g in zip(coef, self.points[i:j], self.weights[i:j]):
            c *= g
            x += c * a
            y += c * b
            z += c * d
            w += c
        return x, y, z, w

    def _point(self, t):
        if t in self._ends:
            return self._ends[t]
        x, y, z, w = self._sums(*self.axis.basis(t))
        return (x / w, y / w, z / w)

    def _deriv(self, t):
        i, n, d = self.axis.basis(t, 1)
        x, y, z, w = self._sums(i, n)
        a, b, c, e = self._sums(i, d)
        return ((a - e * x / w) / w, (b - e * y / w) / w, (c - e * z / w) / w)

    def derivative(self, t):
        """dC/dt for t in [0, 1]."""
        return _g.pack([self._deriv(a) for a in _g.as_list(t)])

    def transformed(self, scale=1.0, matrix=None, offset=(0.0, 0.0, 0.0)):
        """scale * matrix * p + offset, applied to the control points."""
        f, _ = _mapper(scale, matrix, offset)
        a = self.axis
        return NurbsCurve(a.p, a.k, [f(p) for p in self.points], self.weights,
                          (a.lo, a.hi))


class NurbsSurface(Surface):
    """points[i][j] and weights[i][j]: i runs along u, j along v."""

    def __init__(self, degree_u, degree_v, knots_u, knots_v, points, weights=None,
                 domain=None, flip=False):
        self.points = [[_check_point(p) for p in row] for row in points]
        nu, nv = len(self.points), len(self.points[0]) if points else 0
        if weights is None:
            weights = [[1.0] * nv for _ in range(nu)]
        self.weights = [_check_weights(row) for row in weights]
        if (any(len(r) != nv for r in self.points) or len(self.weights) != nu
                or any(len(r) != nv for r in self.weights)):
            raise ValueError("control points and weights must be full %d x %d tables"
                             % (nu, nv))
        du, dv = domain if domain is not None else (None, None)
        self.au = _Axis(degree_u, knots_u, nu, du)
        self.av = _Axis(degree_v, knots_v, nv, dv)
        self.flip = bool(flip)
        w0 = self.weights[0][0]
        self.rational = any(w != w0 for r in self.weights for w in r)
        # Homogeneous (wx, wy, wz, w) when rational, plain (x, y, z) otherwise.
        self._net = ([[(w*p[0], w*p[1], w*p[2], w) for p, w in zip(r, s)]
                      for r, s in zip(self.points, self.weights)]
                     if self.rational else self.points)
        self._size = max(abs(c) for r in self.points for p in r for c in p) or 1.0
        self._corners = {}
        for a, on, i in ((0.0, self.au.starts_clamped(), 0),
                         (1.0, self.au.ends_clamped(), -1)):
            for b, on2, j in ((0.0, self.av.starts_clamped(), 0),
                              (1.0, self.av.ends_clamped(), -1)):
                if on and on2:
                    self._corners[a, b] = self.points[i][j]
        self._tree = None

    # --- scalar evaluation

    def _point(self, u, v):
        if (u, v) in self._corners:
            return self._corners[u, v]
        i, bu = self.au.basis(u)
        j, bv = self.av.basis(v)
        j1 = j + len(bv)
        x = y = z = 0.0
        if not self.rational:
            for b, row in zip(bu, self._net[i:i + len(bu)]):
                a = c = d = 0.0
                for e, (px, py, pz) in zip(bv, row[j:j1]):
                    a += e * px
                    c += e * py
                    d += e * pz
                x += b * a
                y += b * c
                z += b * d
            return (x, y, z)
        w = 0.0
        for b, row in zip(bu, self._net[i:i + len(bu)]):
            for e, (px, py, pz, pw) in zip(bv, row[j:j1]):
                e *= b
                x += e * px
                y += e * py
                z += e * pz
                w += e * pw
        return (x / w, y / w, z / w)

    def _jet(self, u, v, order):
        """S, Su, Sv and, for order 2, Suu, Suv, Svv."""
        bu, bv = self.au.basis(u, order), self.av.basis(v, order)
        i, j, j1 = bu[0], bv[0], bv[0] + len(bv[1])
        rows = [row[j:j1] for row in self._net[i:i + len(bu[1])]]
        dim = 4 if self.rational else 3
        # Contract over v, then over u, for each pair of derivative orders.
        part = []
        for cv in bv[1:]:
            lines = []
            for row in rows:
                if dim == 3:
                    x = y = z = 0.0
                    for e, (a, b, c) in zip(cv, row):
                        x += e * a
                        y += e * b
                        z += e * c
                    lines.append((x, y, z))
                else:
                    x = y = z = w = 0.0
                    for e, (a, b, c, d) in zip(cv, row):
                        x += e * a
                        y += e * b
                        z += e * c
                        w += e * d
                    lines.append((x, y, z, w))
            part.append(lines)

        def mix(cu, lines):
            x = y = z = 0.0
            if dim == 3:
                for e, (a, b, c) in zip(cu, lines):
                    x += e * a
                    y += e * b
                    z += e * c
                return (x, y, z)
            w = 0.0
            for e, (a, b, c, d) in zip(cu, lines):
                x += e * a
                y += e * b
                z += e * c
                w += e * d
            return (x, y, z, w)

        out = [mix(bu[1], part[0]), mix(bu[2], part[0]), mix(bu[1], part[1])]
        if order == 2:
            out += [mix(bu[3], part[0]), mix(bu[2], part[1]), mix(bu[1], part[2])]
        if dim == 3:
            return out
        a, au, av = out[:3]
        w, wu, wv = a[3], au[3], av[3]
        s = (a[0]/w, a[1]/w, a[2]/w)
        su = tuple((au[c] - wu*s[c]) / w for c in (0, 1, 2))
        sv = tuple((av[c] - wv*s[c]) / w for c in (0, 1, 2))
        if order == 1:
            return [s, su, sv]
        auu, auv, avv = out[3:]
        return [s, su, sv,
                tuple((auu[c] - 2*wu*su[c] - auu[3]*s[c]) / w for c in (0, 1, 2)),
                tuple((auv[c] - wu*sv[c] - wv*su[c] - auv[3]*s[c]) / w
                      for c in (0, 1, 2)),
                tuple((avv[c] - 2*wv*sv[c] - avv[3]*s[c]) / w for c in (0, 1, 2))]

    def _derivs(self, u, v):
        return tuple(self._jet(u, v, 1)[1:])

    # --- arrays

    def point(self, u, v):
        if _np is None:
            return Surface.point(self, u, v)
        return self._point_numpy(u, v)

    def _point_numpy(self, u, v):
        """UNTESTED when written: numpy was not installed on the development machine.

        test_nurbs.NumpyPath compares it with the scalar code and runs by itself once
        numpy is there. Do not rely on this path before that test has passed.
        """
        u, v = _g.pair(u, v)
        if not u:
            return _np.empty((0, 3))
        if not hasattr(self, "_net_np"):
            self._net_np = _np.array(self._net, dtype=_np.float64)
        i, bu = self._basis_numpy(self.au, _np.array(u, dtype=_np.float64))
        j, bv = self._basis_numpy(self.av, _np.array(v, dtype=_np.float64))
        ii = i[:, None, None] + _np.arange(self.au.p + 1)[None, :, None]
        jj = j[:, None, None] + _np.arange(self.av.p + 1)[None, None, :]
        s = _np.einsum("na,nb,nabc->nc", bu, bv, self._net_np[ii, jj])
        if self.rational:
            s = s[:, :3] / s[:, 3:]
        for (a, b), p in self._corners.items():
            s[(_np.array(u) == a) & (_np.array(v) == b)] = p
        return s

    @staticmethod
    def _basis_numpy(ax, s):
        k, p = _np.array(ax.k), ax.p
        t = _np.where(s >= 1.0, ax.hi, ax.lo + s * ax.width)
        part = k[p + 1:ax.n]
        i = p + _np.where(t >= ax.hi, _np.searchsorted(part, t, "left"),
                          _np.searchsorted(part, t, "right"))
        vals = [_np.ones_like(t)]
        for j in range(1, p + 1):
            low, vals, saved = vals, [], _np.zeros_like(t)
            for r in range(j):
                left, right = k[i + 1 - j + r], k[i + 1 + r]
                h = right - left
                vals.append(saved + low[r] * ((right - t) / h))
                saved = low[r] * ((t - left) / h)
            vals.append(saved)
        return i - p, _np.stack(vals, axis=1)

    # --- projection: k-d tree over knot-following seeds, then Newton

    def _seed_points(self):
        if not hasattr(self, "_seed_cache"):
            us, vs = self.au.seeds(24), self.av.seeds(8)
            self._seed_cache = [(a, b, self._point(a, b), i, j)
                                for i, a in enumerate(us) for j, b in enumerate(vs)]
        return self._seed_cache

    def _starts(self, p, count=12, most=4):
        """Nearest seed of each separate patch (say both sides of a thin edge)."""
        if self._tree is None:
            self._tree = _build_tree([(s[2], n) for n, s in
                                      enumerate(self._seed_points())])
        best = []
        _nearest(self._tree, p, count, best)
        seeds, groups = self._seed_cache, []
        for _, n in best:
            i, j = seeds[n][3:]
            touching = [g for g in groups if any(abs(i-a) <= 1 and abs(j-b) <= 1
                                                 for a, b in g[1])]
            if not touching:
                groups.append((seeds[n], [(i, j)]))
            else:
                first = touching[0]
                first[1].append((i, j))
                for g in touching[1:]:
                    first[1].extend(g[1])
                    groups.remove(g)
        return [(g[0][0], g[0][1]) for g in groups[:most]]

    def _project(self, p):
        return min((self._refine(p, u, v) for u, v in self._starts(p)),
                   key=lambda r: r[3])

    def _refine(self, p, u, v, iters=50):
        """Newton on the squared distance inside the unit square, with step halving."""
        small = 1e-7 * self._size
        jet = self._jet(u, v, 2)
        px, py, pz = p
        for _ in range(iters):
            q, su, sv, suu, suv, svv = jet
            r = (px - q[0], py - q[1], pz - q[2])
            d2 = dot(r, r)
            f, g = dot(su, r), dot(sv, r)
            a, b, c = dot(su, su), dot(su, sv), dot(sv, sv)
            # Parameters held at a bound that the step would leave are frozen.
            fu = (u <= 0.0 and f <= 0) or (u >= 1.0 and f >= 0) or a == 0.0
            fv = (v <= 0.0 and g <= 0) or (v >= 1.0 and g >= 0) or c == 0.0
            if fu and fv:
                break
            ha, hb, hc = a - dot(r, suu), b - dot(r, suv), c - dot(r, svv)
            newton = True
            if fu:
                newton = hc > 1e-3 * c
                du, dv = 0.0, g / (hc if newton else c)
            elif fv:
                newton = ha > 1e-3 * a
                du, dv = f / (ha if newton else a), 0.0
            else:
                det = ha * hc - hb * hb
                newton = ha > 0.0 and hc > 0.0 and det > 1e-6 * ha * hc
                if not newton:
                    ha, hb, hc, det = a, b, c, a * c - b * b
                if det > 1e-12 * a * c:
                    du, dv = (f*hc - g*hb) / det, (g*ha - f*hb) / det
                else:
                    du, dv = f / a, g / c
            move = abs(du) * math.sqrt(a) + abs(dv) * math.sqrt(c)
            if move <= small and newton:
                # Too close for the distance to show progress; Newton is quadratic here.
                u, v = clamp(u + du), clamp(v + dv)
                if move <= 1e-3 * small:
                    jet = (self._point(u, v),)
                    break
                jet = self._jet(u, v, 2)
                continue
            done = False
            for du, dv in ((du, dv), (0.0 if fu else f / a, 0.0 if fv else g / c)):
                step = 1.0
                while step > 1e-9:
                    un, vn = clamp(u + step * du), clamp(v + step * dv)
                    trial = self._jet(un, vn, 2)
                    if _g.dist(trial[0], p) ** 2 < d2:
                        done = True
                        break
                    step *= 0.5
                if done:
                    break
            if not done:
                break
            u, v, jet = un, vn, trial
        return u, v, jet[0], _g.dist(jet[0], p)

    # --- derived shapes

    def iso(self, u=None, v=None):
        """The curve at constant u or constant v, e.g. iso(v=0) for that boundary."""
        if (u is None) == (v is None):
            raise ValueError("give exactly one of u and v")
        ax, other = (self.au, self.av) if u is not None else (self.av, self.au)
        i, vals = ax.basis(clamp(u if u is not None else v))
        pts, wts = [], []
        for m in range(other.n):
            x = y = z = w = 0.0
            for c, b in enumerate(vals):
                a, e = (i + c, m) if u is not None else (m, i + c)
                p, g = self.points[a][e], b * self.weights[a][e]
                x += g * p[0]
                y += g * p[1]
                z += g * p[2]
                w += g
            pts.append((x / w, y / w, z / w))
            wts.append(w)
        return NurbsCurve(other.p, other.k, pts, wts, (other.lo, other.hi))

    def transformed(self, scale=1.0, matrix=None, offset=(0.0, 0.0, 0.0)):
        """scale * matrix * p + offset. A mirroring map toggles flip, so a normal that
        pointed into the air still does."""
        f, mirrored = _mapper(scale, matrix, offset)
        a, b = self.au, self.av
        return NurbsSurface(a.p, b.p, a.k, b.k, [[f(p) for p in r] for r in self.points],
                            self.weights, ((a.lo, a.hi), (b.lo, b.hi)),
                            self.flip != mirrored)


def _build_tree(items, leaf=8):
    if len(items) <= leaf:
        return items
    lo = [min(p[c] for p, _ in items) for c in (0, 1, 2)]
    hi = [max(p[c] for p, _ in items) for c in (0, 1, 2)]
    ax = max((0, 1, 2), key=lambda c: hi[c] - lo[c])
    items = sorted(items, key=lambda s: s[0][ax])
    m = len(items) // 2
    return (ax, items[m][0][ax], _build_tree(items[:m], leaf),
            _build_tree(items[m:], leaf))


def _nearest(node, p, count, best):
    """Fill best with the count nearest (squared distance, index), sorted."""
    if isinstance(node, list):
        x, y, z = p
        for (a, b, c), n in node:
            a -= x
            b -= y
            c -= z
            d = a*a + b*b + c*c
            if len(best) < count or d < best[-1][0]:
                best.append((d, n))
                best.sort()
                del best[count:]
        return
    ax, cut, left, right = node
    gap = p[ax] - cut
    near, far = (left, right) if gap < 0.0 else (right, left)
    _nearest(near, p, count, best)
    if len(best) < count or gap * gap < best[-1][0]:
        _nearest(far, p, count, best)


def line(a, b):
    return NurbsCurve(1, (0.0, 0.0, 1.0, 1.0), (a, b))


def arc(center, radius, start, sweep, z=0.0):
    """Exact circular arc in the plane z = constant; angles in radians."""
    if not (radius > 0.0 and 0.0 < abs(sweep) <= 2 * math.pi * (1 + 1e-12)):
        raise ValueError("bad arc: radius %r, sweep %r" % (radius, sweep))
    m = max(1, math.ceil(abs(sweep) / (math.pi / 2) - 1e-9))
    h = sweep / m / 2
    pts, wts, knots = [], [], [0.0] * 3
    for q in range(2 * m + 1):
        r = radius / math.cos(h) if q % 2 else radius
        t = start + q * h
        pts.append((center[0] + r * math.cos(t), center[1] + r * math.sin(t), z))
        wts.append(math.cos(h) if q % 2 else 1.0)
    for q in range(1, m):
        knots += [q / m] * 2
    return NurbsCurve(2, knots + [1.0] * 3, pts, wts)
