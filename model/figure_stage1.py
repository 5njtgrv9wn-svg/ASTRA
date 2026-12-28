"""Draws figures/stage1/model/naca0012.svg. Run: python3 -m model.figure_stage1"""
import math
import os

from . import naca0012 as n
from .spline import maximum
from .svg import BLUE, INK, MUTED, Axes, Drawing

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "figures", "stage1", "model", "naca0012.svg")
FACTOR = 1.008930411365        # chord at which the original 1933 section closes
FILL = "#e8f0fb"


def measure():
    """Dimensions measured on the shape that the mesh team receives."""
    pts = [n.section(i/20000) for i in range(20001)]
    thickness, where = maximum(lambda x: 2.0*n.thickness(x), 0.01, 0.99)
    # Curvature at the leading edge from central differences of the slope.
    h = 1e-5
    a, b, (dx, dz) = n.slope(0.5-h), n.slope(0.5+h), n.slope(0.5)
    ax, az = (b[0]-a[0])/(2*h), (b[1]-a[1])/(2*h)
    radius = math.hypot(dx, dz)**3/abs(dx*az - dz*ax)
    sx, sz = n.slope(1.0)
    return {"chord": max(p[0] for p in pts) - min(p[0] for p in pts),
            "thickness": thickness, "where": where, "radius": radius,
            "gap": n.section(1.0)[1] - n.section(0.0)[1],
            "angle": 2*math.degrees(math.atan2(-sz, sx))}


def outline(t0, t1, count=1500):
    return [n.section(t0 + (t1-t0)*i/count) for i in range(count+1)]


def draw(path=OUT):
    m = measure()
    d = Drawing(1600, 1600, "NACA 0012 section used in stage 1")
    d.text(60, 52, "NACA 0012 as used in stage 1", 30, bold=True)
    d.text(60, 82, "NASA's version with a sharp trailing edge. Lengths are in chords. "
           "Each drawing has the same scale in x and z.", 18, color=MUTED)

    # Whole section
    a = Axes(d, (130, 150, 1410, 340), (-0.04, 1.04), (-0.1, 0.1), equal=True)
    a.frame("Whole section", "x", "z", [i/10 for i in range(11)], [-0.1, -0.05, 0, 0.05, 0.1])
    a.line(outline(0, 1), fill=FILL)
    (x0, zc), (x1, _) = a.px(0, 0), a.px(1, 0)
    d.line(x0, zc, x1, zc, MUTED, 1, "10 5")
    yd = a.px(0, -0.092)[1]
    for x in (x0, x1):
        d.line(x, zc + 6, x, yd + 8, MUTED, 1)
    d.arrow(x0, yd, x1, yd, both=True)
    d.text(a.px(0.62, 0)[0], yd - 8, "chord %.4f" % m["chord"], 18, "middle")
    xm, top = a.px(m["where"], m["thickness"]/2)
    d.arrow(xm, a.px(0, -m["thickness"]/2)[1], xm, top, both=True)
    d.text(xm + 14, zc - 14, "maximum thickness %.4f at x = %.4f" % (m["thickness"], m["where"]))

    # Leading edge
    r = m["radius"]
    a = Axes(d, (130, 610, 620, 340), (-0.004, 0.056), (-0.0225, 0.0225), equal=True)
    a.frame("Leading edge, enlarged", "x", "z", [0, .01, .02, .03, .04, .05, .06],
            [-0.02, -0.01, 0, 0.01, 0.02])
    a.line(outline(0.3, 0.7), fill=FILL)
    a.line([(r - r*math.cos(2*math.pi*i/240), r*math.sin(2*math.pi*i/240))
            for i in range(241)], INK, 1.5, "7 5")
    c, e = a.px(r, 0), a.px(r + r*math.cos(2.4), r*math.sin(2.4))
    d.dot(*c)
    d.arrow(c[0], c[1], e[0], e[1])
    right = a.px(2*r, 0)[0] + 14
    d.text(right, c[1] - 4, "leading-edge radius %.5f" % r)
    d.text(right, c[1] + 20, "(dashed: circle of this radius)", 16, color=MUTED)

    # Trailing edge
    a = Axes(d, (920, 610, 620, 340), (0.973, 1.003), (-0.0082, 0.0082), equal=True)
    a.frame("Trailing edge, enlarged", "x", "z", [.975, .98, .985, .99, .995, 1.0],
            [-0.008, -0.004, 0, 0.004, 0.008])
    a.line(outline(0.98, 1.0) + outline(0.0, 0.02), fill=FILL)
    tip = a.px(1, 0)
    d.arrow(tip[0] - 60, tip[1] - 95, tip[0] - 5, tip[1] - 8)
    d.text(tip[0] - 60, tip[1] - 128, "sharp: both surfaces", 18, "middle")
    d.text(tip[0] - 60, tip[1] - 105, "end at (1, 0)", 18, "middle")
    d.text(a.px(0.9835, 0)[0], a.px(0, 0)[1] + 6, "angle between surfaces %.1f°" % m["angle"],
           18, "middle")

    # Table
    y = 1062
    d.text(60, y, "Dimensions", 20, bold=True)
    cols = (60, 400, 560, 720, 880)
    y += 34
    for x, s in zip(cols, ("", "Our shape", "Published", "Difference", "Source of the published value")):
        d.text(x, y, s, 17, color=MUTED)
    d.line(60, y + 9, 1540, y + 9, MUTED, 1)
    pub_r = 1.1019*0.12**2/FACTOR
    rows = (
        ("Chord", m["chord"], 1.0, 5, "NASA TMR, NACA 0012 case page [S2]"),
        ("Maximum thickness", m["thickness"], 0.12/FACTOR, 5,
         "0.12 for the original section, NASA page [S2]; rescaled*"),
        ("Position of maximum thickness", m["where"], 0.30/FACTOR, 5,
         "0.30 for the original section, Wikipedia: NACA airfoil; rescaled*"),
        ("Leading-edge radius", m["radius"], pub_r, 5,
         "1.1019 × 0.12², Wikipedia, citing Leishman; rescaled*"),
        ("Trailing-edge thickness", m["gap"], 0.0, 5, "NASA TMR, NACA 0012 case page [S2]"),
        ("Angle between surfaces at trailing edge", m["angle"], None, 1, "no published value to hand"),
    )
    for name, ours, pub, digits, src in rows:
        y += 29
        d.text(cols[0], y, name, 17)
        d.text(cols[1], y, "%.*f%s" % (digits, ours, "" if pub is not None else "°"), 17)
        d.text(cols[2], y, "-" if pub is None else "%.*f" % (digits, pub), 17)
        if pub is not None:
            diff = ours - pub
            d.text(cols[3], y, "0" if abs(diff) < 0.5*10**-digits else "%+.*f" % (digits, diff), 17)
        d.text(cols[4], y, src, 17)
    d.text(60, y + 34, "* NASA extends the original 12% section until it closes and divides all "
           "lengths by 1.008930411365, so this version is 11.9% thick, not 12%.", 16, color=MUTED)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d.save(path)
    return m


if __name__ == "__main__":
    for key, value in draw().items():
        print("%-10s %.8f" % (key, value))
    print(OUT)
