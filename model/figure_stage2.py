"""Draws figures/stage2/model/rae2822.svg. Run: python3 -m model.figure_stage2"""
import csv
import os

from .api import load
from .svg import INK, MUTED, Axes, Drawing

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "figures", "stage2", "model", "rae2822.svg")
FILL, UPPER, LOWER = "#e8f0fb", "#2a6fc9", "#c2571a"


def draw(path=OUT):
    s, i = load("rae2822").spline, load("rae2822").info

    def outline(a, b, n=1500):
        return [s.section(a + (b-a)*k/n) for k in range(n+1)]
    d = Drawing(1600, 1600, "RAE 2822 section used in stage 2")
    d.text(60, 52, "RAE 2822 as used in stage 2", 30, bold=True)
    d.text(60, 82, "Smooth curve through NASA's 65 measured points per side. Lengths are in chords; "
           "x and z have the same scale.", 18, color=MUTED)

    a = Axes(d, (130, 150, 1410, 340), (-0.04, 1.04), (-0.1, 0.1), equal=True)
    a.frame("Whole section and measured points", "x", "z", [k/10 for k in range(11)],
            [-0.1, -0.05, 0, 0.05, 0.1])
    a.line(outline(0, 1), fill=FILL)
    for p in s.points:
        d.dot(*a.px(*p), r=3)
    x = i["max_thickness_x"]
    lo, hi = s.surfaces_at(x)
    d.arrow(*a.px(x, lo), *a.px(x, hi), both=True)
    d.text(a.px(x, 0)[0] + 14, a.px(0, 0)[1] - 10,
           "maximum thickness %.4f at x = %.3f" % (i["max_thickness"], x))

    a = Axes(d, (130, 610, 620, 340), (-0.004, 0.056), (-0.0225, 0.0225), equal=True)
    a.frame("Leading edge, enlarged", "x", "z", [0, .01, .02, .03, .04, .05, .06],
            [-0.02, -0.01, 0, 0.01, 0.02])
    a.line(outline(0.3, 0.7), fill=FILL)
    for p in s.points:
        if p[0] < 0.045 and abs(p[1]) < 0.0225:
            d.dot(*a.px(*p))
    d.text(a.px(0.02, 0)[0], a.px(0, 0)[1] + 6, "nose radius %.4f" % i["leading_edge_radius"])

    a = Axes(d, (920, 610, 620, 340), (0.973, 1.003), (-0.0062, 0.0102), equal=True)
    a.frame("Trailing edge, enlarged", "x", "z", [.975, .98, .985, .99, .995, 1.0],
            [-0.004, 0, 0.004, 0.008])
    a.line(outline(0.98, 1.0) + outline(0.0, 0.02), fill=FILL)
    for p in s.points:
        if p[0] > 0.975:
            d.dot(*a.px(*p))
    d.text(a.px(0.9965, 0)[0], a.px(0, 0.0065)[1], "sharp: both sides end at (1, 0)", 18, "middle")

    a = Axes(d, (130, 1070, 900, 430), (0, 1), (1.3, -1.4))
    a.frame("Measured surface pressure (upward is suction)", "x", "cp", [k/10 for k in range(11)],
            [-1.2, -0.8, -0.4, 0, 0.4, 0.8, 1.2])
    with open(os.path.join(ROOT, "data", "rae2822", "cp_experiment.csv")) as f:
        rows = list(csv.DictReader(r for r in f if not r.startswith("#")))
    for r in rows:
        d.dot(*a.px(float(r["x"]), float(r["cp"])), 4.5, UPPER if r["surface"] == "upper" else LOWER)
    q = a.px(0.6, -1.05)
    d.text(q[0] + 10, q[1], "shock, x = 0.525 to 0.575", 18, color=INK)
    y = 1110
    for color, t in ((UPPER, "upper surface"), (LOWER, "lower surface")):
        d.dot(1080, y - 6, 5, color)
        d.text(1096, y, t)
        y += 30
    for t in ("Conditions", "Mach 0.729, angle 2.31°", "Reynolds number 6.5 million", "",
              "Source: NASA Glenn, WIND validation archive,",
              "from Cook, McDonald and Firmin, AGARD AR-138."):
        d.text(1080, y + 20, t, 18, bold=t == "Conditions")
        y += 28
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d.save(path)


if __name__ == "__main__":
    draw()
    print(OUT)
