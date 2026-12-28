"""RAE 2822 from NASA's coordinate file, chord 1. PLAN.md 3.1 [S4].

The coordinates are read from data/rae2822/coordinates.csv: '#' comment lines,
then rows surface,x,z with surface = upper or lower, each surface listed from
leading edge to trailing edge. A row holding just those column names is allowed.
Coordinates are used exactly as given: never scaled, shifted, closed or smoothed.
"""
import csv
import math
import os

from .geometry import ExtrudedAirfoil, Geometry, Line, SectionCurve
from .spline import AirfoilSpline

SOURCE = "https://www.grc.nasa.gov/www/wind/valid/raetaf/raetaf.html"
PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                    "data", "rae2822", "coordinates.csv")


def read_coordinates(path=PATH):
    """Returns (upper, lower, comment lines). Raises ValueError on a bad file."""
    if not os.path.isfile(path):
        raise FileNotFoundError(
            "NASA's RAE 2822 coordinates are not in place: expected %s with columns "
            "surface,x,z (source: %s)" % (path, SOURCE))
    sides, comments, first = {"upper": [], "lower": []}, [], True
    with open(path, encoding="utf-8-sig", newline="") as f:
        for number, line in enumerate(f, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                comments.append(line.lstrip("#").strip())
                continue
            row = [c.strip() for c in next(csv.reader([line]))]
            header, first = first and [c.lower() for c in row] == ["surface", "x", "z"], False
            if header:
                continue
            try:
                side, x, z = row
                x, z = float(x), float(z)
                if not (math.isfinite(x) and math.isfinite(z)):
                    raise ValueError
                sides[side.lower()].append((x, z))
            except (ValueError, KeyError):
                raise ValueError("%s line %d: expected upper|lower,x,z but found %r"
                                 % (path, number, line)) from None
    for name, p in sides.items():
        if len(p) < 3:
            raise ValueError("%s: too few %s points (%d)" % (path, name, len(p)))
        if any(b[0] <= a[0] for a, b in zip(p, p[1:])):
            raise ValueError("%s: x must increase from leading to trailing edge on the "
                             "%s surface" % (path, name))
    return sides["upper"], sides["lower"], comments


def build(path=PATH):
    upper, lower, comments = read_coordinates(path)
    gap = math.dist(upper[0], lower[0])
    if 0.0 < gap < 1e-6:
        raise ValueError("%s: the surfaces start %.1e apart at the leading edge; make "
                         "the two points identical or clearly distinct" % (path, gap))
    # A leading-edge point listed on both surfaces is used once.
    spline = AirfoilSpline(lower[::-1] + (upper[1:] if gap == 0.0 else upper))
    le, tl, tu = spline.leading_edge, lower[-1], upper[-1]
    if math.hypot(*le) > 2e-3 or max(abs(p[0] - 1.0) for p in (tl, tu)) > 2e-3:
        raise ValueError("%s: expected chord 1 with the leading edge at the origin; found "
                         "leading edge %r, trailing edge %r and %r" % (path, le, tl, tu))
    if tu[1] < tl[1]:
        raise ValueError("%s: the surfaces cross at the trailing edge" % path)

    def across(p):
        return Line((p[0], 0., p[1]), (p[0], 1., p[1]))

    curves = {"airfoil": SectionCurve(spline.section)}
    edges = {"leading_edge": across(le)}
    sharp = tl == tu
    # Always both names; they coincide exactly when the edge is sharp.
    edges["trailing_edge_lower"], edges["trailing_edge_upper"] = across(tl), across(tu)
    if not sharp:
        curves["trailing_edge_base"] = Line((tl[0], 0., tl[1]), (tu[0], 0., tu[1]))
    thickness, where = spline.max_thickness()
    g = Geometry(
        "rae2822", curves=curves,
        surfaces={"airfoil": ExtrudedAirfoil(spline.section, spline.slope)},
        edges=edges,
        info={"source": SOURCE, "file": path, "file_comments": comments, "chord": 1.0,
              "trailing_edge": "sharp" if sharp else "blunt",
              "trailing_edge_thickness": math.dist(tl, tu),
              "points": len(spline.points), "leading_edge": le, "leading_edge_t": spline.t_le,
              "leading_edge_radius": spline.leading_edge_radius,
              "max_thickness": thickness, "max_thickness_x": where})
    g.spline = spline
    return g


def bspline_text(path=PATH):
    from .export import section_shape
    s = build(path).spline
    knots, xz = s.bspline()
    return section_shape("rae2822", 3, knots, xz, {
        "leading_edge": (s.t_le,) + tuple(s.leading_edge),
        "trailing_edge_lower": (0.0,) + s.points[0],
        "trailing_edge_upper": (1.0,) + s.points[-1]})
