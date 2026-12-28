"""Draws figures/stage4/model/crm.svg. Run: python3 -m model.figure_stage4"""
import math
import os

from .api import load
from .crm import CHORD
from .geometry import cross, dot, sub
from .render3d import View, paint, quads
from .svg import INK, MUTED, Axes, Drawing

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "figures", "stage4", "model", "crm.svg")
BODY, WING, TAIL, BASE = (214, 218, 224), (150, 180, 222), (238, 178, 120), (90, 90, 100)
FILL = "#e8f0fb"


GRIDS = {"nose": (50, 36), "tail": (60, 36), "crown": (48, 36), "belly": (8, 48),
         "fairing": (30, 180)}


def facets(g):
    """Facets of both halves, corners in order round the outward normal."""
    def even(n):
        return [i/n for i in range(n+1)]
    round_nose = [0.5 + 0.5*math.copysign(abs(2*i/32-1)**1.5, 2*i/32-1) for i in range(33)]
    f = []
    for n, s in g.surfaces.items():
        keep = None
        if n.startswith("fuselage"):
            part = n[9:]
            nu, nv = GRIDS.get(part, (12, 12))
            # The two end patches run on under their neighbours; leave that part out.
            if part in ("nose", "tail"):
                def keep(u, v, s=s, nose=part == "nose"):
                    x = s._point(u, v)[0]*CHORD
                    return x < 783 if nose else x > 1709
            q = quads(s, even(nu), even(nv), BODY, keep=keep)
        elif n in ("wing", "tail"):
            q = quads(s, round_nose, even(24), WING if n == "wing" else TAIL)
        elif n.endswith("te"):
            q = quads(s, even(1), even(24), BASE)
        else:
            q = quads(s, [a**1.5 for a in even(16)], even(6), WING if "wing" in n else TAIL)
        for c, color in q:
            c = c[::-1] if s.flip else c
            f += [(c, color), ([(x, -y, z) for x, y, z in c[::-1]], color)]
    return f


def show(d, f, view, box):
    """Paints the facets that face the viewer; the airplane is closed, so the others are hidden."""
    paint(d, [(q, c) for q, c in f
              if dot(cross(sub(q[2], q[0]), sub(q[3], q[1])), view.eye) > 0], view, box)


def crossing(curve, y):
    """Point (inches) of a spanwise edge at span station y."""
    lo, hi = 0.0, 1.0
    for _ in range(50):
        m = 0.5*(lo + hi)
        lo, hi = (m, hi) if curve._point(m)[1]*CHORD < y else (lo, m)
    return [c*CHORD for c in curve._point(lo)]


def draw(path=OUT):
    g = load("crm_wbt")
    d = Drawing(1600, 1600, "NASA Common Research Model used in stage 4")
    d.text(60, 52, "Airplane for stage 4: NASA Common Research Model", 30, bold=True)
    d.text(60, 82, "Wide-body transport for Mach 0.85. Stage 4a uses wing and body, 4b adds the tail (orange). "
           "No engines or vertical tail.", 18, color=MUTED)
    f = facets(g)
    show(d, f, View((-0.75, -0.5, 0.55)), (60, 110, 900, 560))
    d.text(1010, 135, "From above", 20, bold=True)
    show(d, f, View((0.0, 0.0, 1.0), up=(-1.0, 0.0, 0.0)), (1010, 150, 530, 540))
    d.text(60, 730, "From the side", 20, bold=True)
    show(d, f, View((0.0, -1.0, 0.0), light=(-0.3, -0.7, 0.6)), (60, 745, 740, 160))
    d.text(860, 730, "From the front", 20, bold=True)
    show(d, f, View((-1.0, 0.0, 0.0), light=(-0.7, -0.3, 0.6)), (860, 745, 680, 160))

    w = g.surfaces["wing"]
    kink = next(v for v in (i/2000 for i in range(2001)) if w._point(0.5, v)[1]*CHORD >= 428)
    for x, title, v in ((130, "Wing section at the body", 0.0), (640, "At the kink, 37% of the half span", kink),
                        (1150, "Where the tip cap starts", 1.0)):
        p = [w._point(i/1500, v) for i in range(1501)]
        le, te = w._point(0.5, v), [0.5*(a+b) for a, b in zip(w._point(0, v), w._point(1, v))]
        c = math.hypot(te[0]-le[0], te[2]-le[2])
        ca, sa = (te[0]-le[0])/c, (te[2]-le[2])/c
        a = Axes(d, (x, 975, 390, 150), (-0.03, 1.03), (-0.12, 0.12), equal=True)
        a.frame(title, "distance / local chord", "", [0, .5, 1], [-0.1, 0, 0.1])
        a.line([(((q[0]-le[0])*ca + (q[2]-le[2])*sa)/c, ((q[2]-le[2])*ca - (q[0]-le[0])*sa)/c)
                for q in p], fill=FILL)

    e = g.edges
    def sweep(pre, y0, y1):
        q = [[a + 0.25*(b-a) for a, b in zip(crossing(e[pre+"leading_edge"], y),
                                             crossing(e[pre+"trailing_edge_upper"], y))]
             for y in (y0, y1)]
        return math.degrees(math.atan2(q[1][0]-q[0][0], y1-y0))
    b = 2*w._point(0.5, 1.0)[1]*CHORD
    length = (e["body_top"]._point(1.0)[0] - e["body_top"]._point(0.0)[0])*CHORD
    wide = 2*max(g.surfaces["fuselage_nose"]._point(0.9, i/200)[1] for i in range(201))*CHORD
    rows = (("Wing span without tip cap, inches", "%.2f" % b, "2313.7   (62.47 at 2.7% model scale)"),
            ("Reference chord, inches", "%.2f   (used as unit length)" % CHORD, "275.8   (7.447 at 2.7% model scale)"),
            ("Wing sweep at quarter chord, degrees", "%.2f" % sweep("", 700, 1100), "not on the page"),
            ("Tail sweep at quarter chord, degrees", "%.2f" % sweep("tail_", 100, 400), "not on the page"),
            ("Tail span without tip cap, inches", "%.2f" % (2*g.surfaces["tail"]._point(.5, 1.)[1]*CHORD),
             "not on the page"),
            ("Body length and width, inches", "%.1f and %.1f" % (length, wide), "not on the page"))
    y, cols = 1215, (60, 480, 860)
    d.text(60, y, "Dimensions", 20, bold=True)
    y += 32
    for q, t in zip(cols, ("", "Our shape", "NASA's model description")):
        d.text(q, y, t, 17, color=MUTED)
    d.line(60, y+9, 1540, y+9, MUTED, 1)
    for row in rows:
        y += 29
        for q, t in zip(cols, row):
            d.text(q, y, t, 17)
    for t in ("Body: NASA's own surfaces, unchanged. Wing and tail: rebuilt as single sheets for meshing, tested to lie "
              "within 0.0014 inch of NASA's surfaces.",
              "The tail's tip cap differs by up to 0.008 inch, because NASA's cap and tail do not quite meet.",
              "Source: NASA Common Research Model site, files DPW4_wb_no_tail_v03 and DPW4_wbt_ihp0_v03 (tail at 0 degrees)."):
        y += 32
        d.text(60, y + 6, t, 16, color=MUTED)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d.save(path)


if __name__ == "__main__":
    draw()
    print(OUT)
