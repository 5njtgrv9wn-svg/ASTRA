"""NASA Common Research Model, half airplane, reference chord 1. PLAN.md 3.1 [S6] [S7].

NASA's file splits the wing into upper and lower, inner and outer patches with unrelated
parameters. The mesh team needs one sheet, so "wing" and "wing_tip" are cubic B-splines through
points taken on NASA's patches; test_crm.py measures the distance between them. The body keeps
NASA's own patches, unchanged, because a single sheet would lose accuracy at the wing-body line.

wing:      u from the lower corner of the blunt trailing edge (0) round the leading edge (0.5)
           to the upper corner (1); v from the body (0) to the start of the tip cap (1).
wing_te:   the blunt trailing edge; u from the lower (0) to the upper corner (1), v as wing.
wing_tip:  u from leading (0) to trailing edge (1); v from the lower side (0) over the
           outermost line (0.5) to the upper side (1). At u = 0 it folds onto one line.
wing_tip_te: closes the trailing edge of the cap, a triangle.
tail, tail_te, tail_tip, tail_tip_te: the same for the horizontal tail (crm_wbt only).
fuselage_*: patches of the body, grouped as "fuselage". fuselage_fairing holds the wing-body line.
"""
import gzip
import math
import os

from . import iges
from .bezier import elevate, joined_knots, pieces
from .export import curve_text, nurbs_curve, nurbs_surface
from .fit import interpolate, join, knots_for, surface_net
from .geometry import Geometry, dist, dot, sub
from .nurbs import NurbsCurve, NurbsSurface

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FOLDER = os.path.join(ROOT, "data", "downloads", "crm")
SITE = "https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/2013/03/"
CHORD = 275.80                    # inches
FRONT, BACK = 779.081, 1713.569   # inches; where the nose patch ends and the tail patch starts
SIDE = 200                        # intervals from leading to trailing edge


class Side:
    """One side (upper or lower) of a wing patch; a runs from leading (0) to trailing edge (1)."""
    def __init__(self, surface, le_at_one):
        self.s, self.flip = surface, le_at_one
        self.knots = sorted(set(surface.av.k))

    def curve(self, v):
        c = self.s.iso(v=v)
        return (lambda a: c._point(1.0-a)) if self.flip else c._point

    def le(self, v):
        return self.s._point(1.0 if self.flip else 0.0, v)


def spread(w):
    """Arc fraction for w in [0, 1]: slope 0.06 at the leading and 0.12 at the trailing edge,
    where NASA's sections curve strongly over the last 1% of chord."""
    return w*(0.06 + w*(2.76 - 1.82*w))


class CutSide(Side):
    """One side of the tail plane, whose patch runs on into the body: v = 0 is the body line.
    root: function a -> v of the patch at the body."""
    def __init__(self, surface, le_at_one, root):
        super().__init__(surface, le_at_one)
        self.root = root

    def curve(self, v):
        def at(a):
            r = self.root(a)
            return self.s._point(1.0-a if self.flip else a, r + (1.0-r)*v)
        return at

    def le(self, v):
        return self.curve(v)(0.0)


class CapSide:
    """One side of the tail's tip cap: a front and an aft patch, u from the rim to the ridge."""
    def __init__(self, front, aft, le_at_one):
        self.f, self.b, self.flip = front, aft, le_at_one
        self.knots = [i/8 for i in range(9)]

    def curve(self, v):
        f, b = self.f.iso(u=v)._point, self.b.iso(u=v)._point
        if self.flip:                         # v of these patches runs from trailing to leading edge
            return lambda a: f(1.0-2.0*a) if a < 0.5 else b(2.0-2.0*a)
        return lambda a: f(2.0*a) if a < 0.5 else b(2.0*a-1.0)

    def le(self, v):
        return self.curve(v)(0.0)


def by_arc(curve, n=SIDE, fine=1600):
    """n + 1 points on the curve at arc fractions spread(k/n)."""
    pts = [curve(k/fine) for k in range(fine+1)]
    s = [0.0]
    for p, q in zip(pts, pts[1:]):
        s.append(s[-1] + dist(p, q))
    out, m = [pts[0]], 0
    for k in range(1, n):
        t = s[-1]*spread(k/n)
        while m < fine-1 and s[m+1] < t:
            m += 1
        i = min(max(m-1, 0), fine-3)          # inverse cubic interpolation of s -> parameter
        a = 0.0
        for p in range(4):
            f = 1.0
            for q in range(4):
                if q != p:
                    f *= (t - s[i+q])/(s[i+p] - s[i+q])
            a += f*(i+p)/fine
        out.append(curve(a))
    return out + [pts[-1]]


def match_le(low, target, v):
    """Parameter v at which the lower patch passes the point target on the leading edge."""
    for _ in range(40):
        p = low.le(v)
        h = 1e-6 if v < 0.5 else -1e-6
        q = low.le(v + h)
        d = [(b-a)/h for a, b in zip(p, q)]
        step = sum(c*(t-a) for c, t, a in zip(d, target, p))/sum(c*c for c in d)
        v = min(1.0, max(0.0, v + step))
        if abs(step) < 1e-13:
            break
    return v


def panel(up, low, stations):
    """grid[i][j]: i from lower trailing edge round the nose to upper one, j along stations."""
    cols = []
    for v in stations:
        w = v if v in (0.0, 1.0) else match_le(low, up.le(v), v)
        a, b = by_arc(up.curve(v)), by_arc(low.curve(w))
        cols.append(b[::-1] + a[1:])
    return [[c[i] for c in cols] for i in range(len(cols[0]))]


def stations(side, per):
    """Span stations: per intervals in each knot span of NASA's patch, where its curvature
    jumps. Returns the values of v and the indices of the knots."""
    k = side.knots
    out = [a + (b-a)*i/per for a, b in zip(k, k[1:]) for i in range(per)] + [1.0]
    return out, list(range(0, len(out), per))


def wing_pairs(patch):
    """[(upper, lower, intervals per knot span)]: the panels from root to tip, then the cap."""
    return [(Side(patch["upper_"+q], True), Side(patch["lower_"+q], False), n)
            for q, n in (("in", 8), ("out", 5), ("tip", 5))]


def sheets(pairs, name):
    """The surfaces name, name_te, name_tip and name_tip_te."""
    k = [i/SIDE/2 for i in range(SIDE+1)]
    halves = (k, [0.5 + a for a in k])

    def net(grid, v, cuts):
        """Knots and control net, pieced together at the nose line and at the cuts."""
        nets = []
        for x, rows in zip(halves, (grid[:SIDE+1], grid[SIDE:])):
            cols = [surface_net(x, v[a:b+1], [r[a:b+1] for r in rows])
                    for a, b in zip(cuts, cuts[1:])]
            nets.append([join([(v[a:b+1], c[i]) for (a, b), c in zip(zip(cuts, cuts[1:]), cols)])[1]
                         for i in range(SIDE+1)])
        nets[0][-1] = nets[1][0]
        return join([(halves[0], nets[0]), (halves[1], nets[1])])

    def v_knots(v, cuts):
        return join([(v[a:b+1], v[a:b+1]) for a, b in zip(cuts, cuts[1:])])[0]
    # Panels in span direction; v is shared out by the length of the leading edge.
    done, grid, v, cuts = 0.0, None, None, None
    for up, low, per in pairs[:-1]:
        x, c = stations(up, per)
        g = panel(up, low, x)
        size = dist(g[SIDE][0], g[SIDE][-1])
        x = [done + size*q for q in x]
        if grid is None:
            grid, v, cuts = g, x, c
        else:                                 # one curve for both sides of the joint
            grid = [p[:-1] + q for p, q in zip(grid, g)]
            cuts = cuts + [len(v)-1 + q for q in c[1:]]
            v = v + x[1:]
        done += size
    v = [q/done for q in v]
    vt, ct = stations(pairs[-1][0], pairs[-1][2])
    gt = panel(pairs[-1][0], pairs[-1][1], vt)
    for p, q in zip(gt, grid):
        p[0] = q[-1]
    for i in range(SIDE+1):                   # upper and lower side end on the same ridge
        gt[SIDE-i][-1] = gt[SIDE+i][-1]
    ku, rows = net(grid, v, cuts)
    kv = v_knots(v, cuts)
    wing = NurbsSurface(3, 3, ku, kv, rows)
    _, nt = net(gt, vt, ct)
    kt = v_knots(vt, ct)
    # Cap: lower half from rim to ridge, then the upper half back to the rim.
    m = (len(nt)-1)//2
    cap = [nt[m-i] + nt[m+i][-2::-1] for i in range(m+1)]
    kc = [0.5*q for q in kt[:-1]] + [1.0 - 0.5*q for q in kt[-5::-1]]
    tip = NurbsSurface(3, 3, knots_for([2*q for q in k]), kc, cap, flip=True)
    base = NurbsSurface(1, 3, [0., 0., 1., 1.], kv, [rows[0], rows[-1]])
    tip_base = NurbsSurface(1, 3, [0., 0., 1., 1.], kt, [nt[0], nt[-1]])
    base.flip = tip_base.flip = True
    return {name: wing, name+"_tip": tip, name+"_te": base, name+"_tip_te": tip_base}


def snap(surface):
    """Control points within 1e-5 in of the symmetry plane are put on it."""
    rows = [[(x, 0.0 if abs(y) < 1e-5/CHORD else y, z) for x, y, z in r] for r in surface.points]
    return NurbsSurface(surface.au.p, surface.av.p, surface.au.k, surface.av.k, rows,
                        surface.weights, flip=surface.flip)


# Directory numbers in NASA's files, by our names. The wing patches run from trailing to leading
# edge on the upper side and from leading to trailing edge on the lower side.
FILES = {
    "crm_wb": ("DPW4_wb_no_tail_v03.igs_1.gz",
               {"upper_in": 151, "lower_in": 161, "upper_out": 163, "lower_out": 177,
                "upper_tip": 169, "lower_tip": 171},
               {"nose": 147, "front_upper": 165, "front_side": 113, "front_lower": 115,
                "crown": 217, "belly": 175, "fairing": 157, "rear_upper": 179, "rear_side": 159,
                "rear_lower": 153, "tail": 215}, {}),
    # Same wing and body, patch by patch; horizontal tail at 0 degrees.
    "crm_wbt": ("DPW4_wbt_ihp0_v03.igs_.gz",
                {"upper_in": 265, "lower_in": 271, "upper_out": 309, "lower_out": 325,
                 "upper_tip": 313, "lower_tip": 317},
                {"nose": 231, "front_upper": 311, "front_side": 113, "front_lower": 199,
                 "crown": 327, "belly": 323, "fairing": 275, "rear_upper": 319, "rear_side": 277,
                 "rear_lower": 269, "tail": 197},
                {"upper": 305, "lower": 141, "upper_tip_front": 267, "upper_tip_aft": 143,
                 "lower_tip_front": 329, "lower_tip_aft": 307}),
}
FLIPPED = {"fairing"}
# The nose and tail patches run on under their neighbours, where all are the same cylinder.
# The overlap agrees within 0.0013 in, so their trimming is left out.
TRIM_IGNORED = {"nose", "tail"}


def read(name):
    """NASA's patches in mesh units: (wing, body, tail), each name -> NurbsSurface."""
    path = os.path.join(FOLDER, FILES[name][0])
    if not os.path.isfile(path):
        raise FileNotFoundError("missing %s; download it from %s" % (path, SITE))
    with gzip.open(path, "rt", encoding="latin-1", newline="") as f:
        shapes = iges.loads(f.read()).convert(scale=1.0/CHORD)
    wing, body, tail = {}, {}, {}
    for out, part in ((wing, 1), (tail, 3)):
        for n, de in FILES[name][part].items():
            # The tail's trimming is its body line, which body_cut finds.
            q = shapes.trimmed.get(de)
            out[n] = q.shape.base if q else shapes.surfaces[de].shape
    for n, de in FILES[name][2].items():
        s = shapes.trimmed[de].shape.base if n in TRIM_IGNORED else shapes.surfaces[de].shape
        s = snap(s)
        s.flip = n in FLIPPED
        body[n] = s
    return wing, body, tail


def line_on(edge, surface, start, n=1600):
    """(u, v) curve of an edge on a surface that it touches, as a NurbsCurve (u, v, 0)."""
    x, rows, (u, v) = [i/n for i in range(n+1)], [], start
    for t in x:
        u, v, _, _ = surface._refine(edge._point(t), u, v)
        rows.append((u, v, 0.0))
    return NurbsCurve(3, knots_for(x), [tuple(r) for r in interpolate(x, rows)])


def body_cut(tail, body, n=1200):
    """v of the tail patch where its u line meets the body, as a function of a = u."""
    x, rows, guess, v = [i/n for i in range(n+1)], [], None, 0.1
    for u in x:
        for _ in range(60):                   # Newton on the distance to the body
            q, h = tail._point(u, v), 1e-6
            r = body._project(q) if guess is None else body._refine(q, *guess)
            guess = r[:2]
            e = tuple((b-a)/h for a, b in zip(q, tail._point(u, v+h)))
            m = body._normal(*guess)
            step = dot(sub(r[2], q), m)/dot(e, m)
            v += step
            if abs(step) < 1e-13:
                break
        rows.append((v, 0.0, 0.0))
    c = NurbsCurve(3, knots_for(x), [tuple(r) for r in interpolate(x, rows)])
    return lambda u: c._point(u)[0]


def tail_pairs(t, body):
    up, low = body_cut(t["upper"], body), body_cut(t["lower"], body)
    return [(CutSide(t["upper"], True, lambda a: up(1.0-a)), CutSide(t["lower"], False, low), 32),
            (CapSide(t["upper_tip_front"], t["upper_tip_aft"], True),
             CapSide(t["lower_tip_front"], t["lower_tip_aft"], False), 5)]


def symmetry_line(body, top):
    """Top or bottom line of the body from the nose point to the tail edge, exactly on NASA's
    curves, with y = 0. Degree 5, one Bezier piece per span; t runs nearly with length."""
    v = 0.0 if top else 1.0
    middle = body["crown"].iso(v=0.0) if top else body["belly"].iso(u=0.0)
    parts = [bezier_pieces(body["nose"].iso(v=v), last=FRONT/CHORD), bezier_pieces(middle),
             bezier_pieces(body["tail"].iso(v=v), first=BACK/CHORD)]
    out = parts[0]
    for q in parts[1:]:                       # between these patches the line is straight
        a, b = out[-1][-1], q[0][0]
        out = out + [[tuple(c + (d-c)*i/5 for c, d in zip(a, b)) for i in range(6)]] + q
    s = [0.0]
    for q in out:
        s.append(s[-1] + sum(dist(a, b) for a, b in zip(q, q[1:])))
    pts = [out[0][0]] + [c for q in out for c in q[1:]]
    return NurbsCurve(5, joined_knots([a/s[-1] for a in s], 5), pts)


def bezier_pieces(curve, first=None, last=None):
    """Degree 5 pieces of a curve in the plane y = 0, cut at x = first or x = last."""
    out = []
    for _, _, c in pieces(curve.axis.p, curve.axis.k, curve.points):
        q = [tuple(r) for r in zip(*(elevate(w, 5) for w in zip(*c)))]
        if (first is not None and q[-1][0] <= first) or (last is not None and q[0][0] >= last):
            continue
        for x, keep in ((first, 1), (last, 0)):
            if x is not None and q[0][0] < x < q[-1][0]:
                q = split(q, x)[keep]
        out.append([(a, 0.0, b) for a, _, b in q])
    return out


def split(q, x):
    """Two halves of a Bezier piece, cut where its first coordinate is x."""
    lo, hi = 0.0, 1.0
    for _ in range(60):
        t = 0.5*(lo + hi)
        rows = [q]
        while len(rows[-1]) > 1:
            r = rows[-1]
            rows.append([tuple(a + (b-a)*t for a, b in zip(c, d)) for c, d in zip(r, r[1:])])
        if rows[-1][0][0] < x:
            lo = t
        else:
            hi = t
    return [r[0] for r in rows], [r[-1] for r in rows[::-1]]


def sheet_edges(s, name, patch_name, patch, start):
    """name -> (curve, {surface: (u, v) at both ends, or a (u, v) curve}).
    The edges of the wing have plain names, those of the tail start with tail_."""
    parts = [name + q for q in ("", "_tip", "_te", "_tip_te")]
    w, tip, te, tte = (s[q] for q in parts)
    pre = "" if name == "wing" else name + "_"
    c = (len(w.points)-1)//2
    lower, upper = [r[-1] for r in w.points[c::-1]], [r[-1] for r in w.points[c:]]
    kt, ku, kv = tip.au.k, w.au.k, w.av.k
    line = [0.0, 0.0, 1.0, 1.0]
    out = {
        "leading_edge": (NurbsCurve(3, kv, w.points[c]), {"wing": ((.5, 0.), (.5, 1.))}),
        "trailing_edge_lower": (NurbsCurve(3, kv, w.points[0]),
                                {"wing": ((0., 0.), (0., 1.)), "wing_te": ((0., 0.), (0., 1.))}),
        "trailing_edge_upper": (NurbsCurve(3, kv, w.points[-1]),
                                {"wing": ((1., 0.), (1., 1.)), "wing_te": ((1., 0.), (1., 1.))}),
        "tip_lower": (NurbsCurve(3, kt, lower),
                      {"wing": ((.5, 1.), (0., 1.)), "wing_tip": ((0., 0.), (1., 0.))}),
        "tip_upper": (NurbsCurve(3, kt, upper),
                      {"wing": ((.5, 1.), (1., 1.)), "wing_tip": ((0., 1.), (1., 1.))}),
        "tip_te_lower": (NurbsCurve(3, tte.av.k, tte.points[0]),
                         {"wing_tip": ((1., 0.), (1., .5)), "wing_tip_te": ((0., 0.), (0., 1.))}),
        "tip_te_upper": (NurbsCurve(3, tte.av.k, tte.points[1]),
                         {"wing_tip": ((1., 1.), (1., .5)), "wing_tip_te": ((1., 0.), (1., 1.))}),
        "tip_te_joint": (NurbsCurve(1, line, [te.points[0][-1], te.points[1][-1]]),
                         {"wing_te": ((0., 1.), (1., 1.)), "wing_tip_te": ((0., 0.), (1., 0.))}),
        "wing_body": (NurbsCurve(3, ku, [r[0] for r in w.points]), {"wing": ((0., 0.), (1., 0.))}),
        "wing_body_te": (NurbsCurve(1, line, [te.points[0][0], te.points[1][0]]),
                         {"wing_te": ((0., 0.), (1., 0.))}),
    }
    full = dict(zip(("wing", "wing_tip", "wing_te", "wing_tip_te"), parts))
    out = {(n.replace("wing", name) if "wing" in n else pre + n):
           (c, {full[q]: at for q, at in places.items()}) for n, (c, places) in out.items()}
    line = out[name + "_body"]
    line[1][patch_name] = line_on(line[0], patch, start)
    return out


def build(name="crm_wb"):
    wing, body, tail = read(name)
    s = sheets(wing_pairs(wing), "wing")
    e = sheet_edges(s, "wing", "fuselage_fairing", body["fairing"], (0.0, 0.9999))
    groups = {"fuselage": ["fuselage_" + n for n in body]}
    if tail:
        s.update(sheets(tail_pairs(tail, body["tail"]), "tail"))
        start = body["tail"]._project(s["tail"]._point(0.0, 0.0))[:2]
        e.update(sheet_edges(s, "tail", "fuselage_tail", body["tail"], start))
    e["body_top"] = (symmetry_line(body, True), {})
    e["body_bottom"] = (symmetry_line(body, False), {})
    s.update(("fuselage_" + n, p) for n, p in body.items())
    g = Geometry(name, curves={}, surfaces=s, edges={k: v[0] for k, v in e.items()},
                 info={"source": SITE + FILES[name][0], "scale": 1.0/CHORD, "trailing_edge": "blunt",
                       "nasa_wing": wing, "nasa_tail": tail})
    g.groups = groups
    g.places = {k: v[1] for k, v in e.items()}
    return g


def bspline_text(g):
    out = ["bsp 1 " + g.name]
    for n, s in g.surfaces.items():
        out += nurbs_surface(n, s)
    line = [0.0, 0.0, 1.0, 1.0]
    for n, c in g.edges.items():
        out += nurbs_curve("edge", n, c)
        for surface, where in g.places[n].items():
            if isinstance(where, NurbsCurve):
                out += nurbs_curve("on", n + " " + surface, where)
            else:
                out += curve_text("on", n + " " + surface, 1, line, [p + (0.0,) for p in where])
    for n, members in g.groups.items():
        out.append("group %s %d %s" % (n, len(members), " ".join(members)))
    return out + ["end"]
