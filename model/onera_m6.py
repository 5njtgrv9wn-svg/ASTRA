"""ONERA M6 wing with sharp trailing edge and rounded tip, root chord 1. PLAN.md 3.1 [S5].

Read from NASA's CAD file. NASA splits the wing into ten patches; here the same shape is two
sheets, made the way the shape itself is made:
- every span line of the wing is straight, so the wing is fixed by its root and tip sections;
- the tip cap is the tip section turned about its chord: with z the half thickness and s the
  slope dx/dy of the span line, a point at angle a is (x + s z sin a, y_tip + z sin a, z cos a).
Largest distance to NASA's patches (test_onera_m6.py): wing 3e-9 root chords; cap 5e-6, and
3.4e-5 (0.027 mm on the model) in the small patch at the nose of the cap. NASA's cap starts smoothly;
ours has a crease of up to 1 degree there, while the shapes still agree to 5e-6.

wing:      u from the lower trailing edge (0) round the leading edge (0.5) to the upper one (1),
           v from the symmetry plane (0) to the start of the cap (1). y is linear in v.
wing_tip:  u from leading (0) to trailing edge (1), v from the lower side (0) over the
           outermost line (0.5) to the upper side (1). Pointed at u = 0 and at u = 1.
At the joint, u on the tip equals |2u - 1| on the wing.
"""
import math
import os

from . import bezier, iges
from .export import curve_text, nurbs_surface
from .geometry import Geometry
from .nurbs import NurbsCurve, NurbsSurface

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PATH = os.path.join(ROOT, "data", "downloads", "onera_m6", "AileM6_with_sharp_TE.igs")
SOURCE = ("https://tmbwg.github.io/turbmodels/Onerawingnumerics_grids/"
          "AileM6_with_sharp_TE.igs")
ROOT_CHORD = 810.491484086       # mm, NASA's page; the file agrees
UPPER_MAIN, UPPER_STRIP = 31, 185
R = math.sqrt(0.5)


def upper_section(shapes):
    """Upper side as [(knot length, root coefficients, tip coefficients)] of (x, z), degree 5."""
    main = shapes.trimmed[UPPER_MAIN].shape.base
    if main.rational or main.au.p != 5 or main.av.p != 5 or len(main.points) != 6:
        raise ValueError("the wing patch in this file is not the one expected")
    for j in range(len(main.points[0])):       # straight and even along the span
        a, b = main.points[0][j], main.points[5][j]
        for i in range(6):
            for c in range(3):
                if abs(main.points[i][j][c] - (a[c] + (b[c]-a[c])*i/5)) > 1e-3:   # mm, control points
                    raise ValueError("a span line of the wing is not straight")
    ends = [bezier.pieces(5, main.av.k, main.points[i]) for i in (0, 5)]
    out = [(a[1]-a[0], [(p[0], p[2]) for p in a[2]], [(p[0], p[2]) for p in b[2]])
           for a, b in zip(*ends)]
    # The strip that closes the trailing edge runs straight from the main patch to z = 0.
    line = shapes.trimmed[UPPER_STRIP].shape.outer.model[0]
    te = sorted((line._point(0.0), line._point(1.0)), key=lambda p: p[1])
    strip = []
    for last, end in zip((out[-1][1][-1], out[-1][2][-1]), te):
        if abs(end[2]) > 1e-6:
            raise ValueError("the trailing edge is not at z = 0")
        strip.append([(last[0] + (end[0]-last[0])*k/5, last[1]*(1 - k/5)) for k in range(6)])
    # Knot length that keeps the parameter speed even where the strip starts.
    (h, r, _), (dx, dz) = out[-1], (strip[0][5][c] - strip[0][0][c] for c in (0, 1))
    speed = 5*math.hypot(r[5][0]-r[4][0], r[5][1]-r[4][1])/h
    out.append((math.hypot(dx, dz)/speed, strip[0], strip[1]))
    return out, te[1][1]


def sheets(shapes):
    seg, y_tip = upper_section(shapes)
    k = 1.0/ROOT_CHORD
    total = sum(s[0] for s in seg)
    breaks = [0.0]
    for h, _, _ in seg:
        breaks.append(breaks[-1] + h/total)
    breaks[-1] = 1.0

    def chain(which):
        pts = [seg[0][which][0]]
        for s in seg:
            pts += s[which][1:]
        return pts
    root, tip = chain(1), chain(2)
    yt = y_tip*k

    def pair(j, sign):
        return [(root[j][0]*k, 0.0, sign*root[j][1]*k), (tip[j][0]*k, yt, sign*tip[j][1]*k)]
    n = len(root)
    rows = [pair(j, -1.0) for j in range(n-1, 0, -1)] + [pair(j, 1.0) for j in range(n)]
    full = [(1.0-b)/2 for b in reversed(breaks)] + [(1.0+b)/2 for b in breaks[1:]]
    wing = NurbsSurface(5, 1, bezier.joined_knots(full, 5), [0.0, 0.0, 1.0, 1.0], rows)

    # Tip: rational quadratic half circle times degree-10 pieces, since slope times z is a product.
    arc = [(0.0, -1.0, 1.0), (1.0, -1.0, R), (1.0, 0.0, 1.0), (1.0, 1.0, R), (0.0, 1.0, 1.0)]
    rows, weights = [], []
    for m, (_, a, b) in enumerate(seg):
        x = [p[0]*k for p in b]
        z = [p[1]*k for p in b]
        s = [(q[0]-p[0])/y_tip for p, q in zip(a, b)]
        sz, x, z = bezier.multiply(s, z), bezier.elevate(x, 10), bezier.elevate(z, 10)
        for i in range(1 if m else 0, 11):
            rows.append([(x[i] + sz[i]*sa, yt + z[i]*sa, z[i]*ca) for sa, ca, _ in arc])
            weights.append([w for _, _, w in arc])
    cap = NurbsSurface(10, 2, bezier.joined_knots(breaks, 10),
                       [0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0], rows, weights)
    cap.flip = True
    return wing, cap


def edges(wing, cap):
    """name -> (curve, {surface: (u, v) at both ends}); places are straight in (u, v)."""
    le, half = len(wing.points)//2, wing.au.k[len(wing.au.k)//2:]
    knots = [0.0]*6 + [2*a - 1 for a in half if a > 0.5]

    def across(j):
        return NurbsCurve(1, [0.0, 0.0, 1.0, 1.0], wing.points[j])
    lower = [r[1] for r in wing.points[le::-1]]
    upper = [r[1] for r in wing.points[le:]]
    out = {"leading_edge": (across(le), {"wing": ((0.5, 0.0), (0.5, 1.0))}),
           "trailing_edge_lower": (across(0), {"wing": ((0.0, 0.0), (0.0, 1.0))}),
           "trailing_edge_upper": (across(-1), {"wing": ((1.0, 0.0), (1.0, 1.0))}),
           "tip_lower": (NurbsCurve(5, knots, lower),
                         {"wing": ((0.5, 1.0), (0.0, 1.0)), "wing_tip": ((0.0, 0.0), (1.0, 0.0))}),
           "tip_upper": (NurbsCurve(5, knots, upper),
                         {"wing": ((0.5, 1.0), (1.0, 1.0)), "wing_tip": ((0.0, 1.0), (1.0, 1.0))}),
           "symmetry_line": (NurbsCurve(5, wing.au.k, [r[0] for r in wing.points]),
                             {"wing": ((0.0, 0.0), (1.0, 0.0))})}
    return out


def build(path=PATH):
    shapes = iges.read(path).convert()
    wing, cap = sheets(shapes)
    e = edges(wing, cap)
    g = Geometry("onera_m6", curves={}, surfaces={"wing": wing, "wing_tip": cap},
                 edges={k: v[0] for k, v in e.items()},
                 info={"source": SOURCE, "file": path, "trailing_edge": "sharp",
                       "tip": "rounded", "y_tip": wing.points[0][1][1],
                       "scale": 1.0/ROOT_CHORD})
    g.places = {k: v[1] for k, v in e.items()}
    return g


def bspline_text(path=PATH):
    g = build(path)
    out = ["bsp 1 onera_m6"]
    for name, s in g.surfaces.items():
        out += nurbs_surface(name, s)
    line = [0.0, 0.0, 1.0, 1.0]
    for name, c in g.edges.items():
        out += curve_text("edge", name, c.axis.p, c.axis.k, c.points)
        for surface, (a, b) in g.places[name].items():
            out += curve_text("on", name + " " + surface, 1, line, [a + (0.0,), b + (0.0,)])
    return out + ["end"]
