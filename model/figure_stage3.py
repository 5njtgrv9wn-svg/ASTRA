"""Draws figures/stage3/model/onera_m6.svg. Run: python3 -m model.figure_stage3"""
import math
import os

from .api import load
from .onera_m6 import ROOT_CHORD
from .render3d import View, paint, quads
from .svg import INK, MUTED, Axes, Drawing

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "figures", "stage3", "model", "onera_m6.svg")
FILL, WING, CAP = "#e8f0fb", (205, 217, 232), (238, 178, 120)


def draw(path=OUT):
    g = load("onera_m6")
    w, c = g.surfaces["wing"], g.surfaces["wing_tip"]
    d = Drawing(1600, 1600, "ONERA M6 wing used in stage 3")
    d.text(60, 52, "ONERA M6 wing as used in stage 3", 30, bold=True)
    d.text(60, 82, "NASA's version with a sharp trailing edge and rounded tip. Lengths are in root chords.",
           18, color=MUTED)

    us = [0.5 + 0.5*math.copysign((abs(2*i/160-1))**1.5, 2*i/160-1) for i in range(161)]
    f = quads(w, us, [j/24 for j in range(25)], WING)
    f += quads(c, [(i/60)**1.5 for i in range(61)], [j/16 for j in range(17)], CAP)
    d.text(130, 135, "Wing from above and in front; tip cap in orange", 20, bold=True)
    paint(d, f, View((-0.55, -0.55, 0.9)), (90, 150, 700, 480))

    a = Axes(d, (920, 150, 600, 480), (-0.05, 1.55), (1.55, -0.05), equal=True)
    a.frame("Seen from above", "y (toward the tip)", "x", [0, .5, 1, 1.5], [0, .5, 1, 1.5])
    le = [w._point(0.5, v)[1::-1] for v in (0, 1)]
    te = [w._point(1.0, v)[1::-1] for v in (0, 1)]
    rim = [c._point(i/300, 0.5)[1::-1] for i in range(301)]
    a.line([le[0]] + rim + [te[0], le[0]], fill=FILL)
    a.line([le[1], te[1]], INK, 1.2, "7 5")
    for eta in (0.2, 0.44, 0.65, 0.8, 0.9, 0.96, 0.99):
        a.line([w._point(0.5, eta)[1::-1], w._point(1.0, eta)[1::-1]], "#c2571a", 1.3)
    d.text(1525, 600, "orange: pressure stations", 16, "end", color="#c2571a")

    for (x, title, v) in ((130, "Root section", 0.0), (920, "Section where the tip cap starts", 1.0)):
        p = [w._point(i/1500, v) for i in range(1501)]
        x0, ch = min(q[0] for q in p), max(q[0] for q in p) - min(q[0] for q in p)
        a = Axes(d, (x, 730, 620, 190), (-0.03, 1.03), (-0.13, 0.13), equal=True)
        a.frame(title, "x / local chord", "z / c", [0, .2, .4, .6, .8, 1], [-0.1, 0, 0.1])
        a.line([((q[0]-x0)/ch, q[2]/ch) for q in p], fill=FILL)

    le0, le1, te0, te1 = (w._point(u, v) for u in (0.5, 1.0) for v in (0.0, 1.0))
    ang = lambda p, q: math.degrees(math.atan2(q[0]-p[0], q[1]-p[1]))
    ct, area = te1[0]-le1[0], (1 + te1[0]-le1[0])/2*le1[1]
    mac = 2/3*(1 + ct + ct*ct)/(1 + ct)
    top = max(p[0] for p in rim)
    rows = (("Root chord, mm", 1*ROOT_CHORD*(te0[0]-le0[0]), 810.4915, 4),
            ("Tip chord, mm", ct*ROOT_CHORD, 455.9144, 4),
            ("Semispan to the start of the cap, mm", le1[1]*ROOT_CHORD, 1196.3, 4),
            ("Semispan with rounded tip, mm", top*ROOT_CHORD, 1218.535, 3),
            ("Leading-edge sweep, degrees", ang(le0, le1), 29.9990, 4),
            ("Trailing-edge sweep, degrees", ang(te0, te1), 15.6918, 4),
            ("Half-wing area, root chords squared", area, 1.153151, 6),
            ("Mean aerodynamic chord, root chords", mac, 0.801673, 6))
    y, cols = 1040, (60, 520, 720, 920)
    d.text(60, y, "Dimensions", 20, bold=True)
    y += 34
    for q, t in zip(cols, ("", "Our shape", "NASA's page", "Difference")):
        d.text(q, y, t, 17, color=MUTED)
    d.line(60, y+9, 1540, y+9, MUTED, 1)
    for name, ours, pub, n in rows:
        y += 29
        diff = ours - pub
        for q, t in zip(cols, (name, "%.*f" % (n, ours), "%.*f" % (n, pub),
                               "0" if abs(diff) < 0.5*10**-n else "%+.*f" % (n, diff))):
            d.text(q, y, t, 17)
    for t in ("The rounded-tip value on NASA's page is 0.05 mm larger than the tip in NASA's own CAD file, which we follow.",
              "Distance from NASA's CAD surfaces: wing below 0.00001 mm; tip cap up to 0.03 mm, near its nose.",
              "Source: NASA Turbulence Modeling Resource, ONERA M6 case, file AileM6_with_sharp_TE.igs."):
        y += 32
        d.text(60, y + 6, t, 16, color=MUTED)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d.save(path)


if __name__ == "__main__":
    draw()
    print(OUT)
