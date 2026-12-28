"""Shaded pictures of surfaces as SVG polygons, painted from back to front."""
import math

from .geometry import cross, dot, norm, sub


class View:
    """Parallel projection. eye points from the shape toward the viewer."""
    def __init__(self, eye, up=(0.0, 0.0, 1.0), light=(-0.35, 0.35, 0.87)):
        m = norm(eye)
        self.eye = tuple(c/m for c in eye)
        r = cross(up, self.eye)
        m = norm(r)
        self.right = tuple(c/m for c in r)
        self.up = cross(self.eye, self.right)
        m = norm(light)
        self.light = tuple(c/m for c in light)

    def flat(self, p):
        return dot(p, self.right), dot(p, self.up)


def quads(surface, us, vs, color, mirror=False, keep=None):
    """Facets (points, colour) of a surface sampled at us x vs. mirror adds the left half."""
    grid = [[surface._point(u, v) for v in vs] for u in us]
    out = []
    for i in range(len(us)-1):
        for j in range(len(vs)-1):
            if keep and not keep(0.5*(us[i]+us[i+1]), 0.5*(vs[j]+vs[j+1])):
                continue
            q = [grid[i][j], grid[i+1][j], grid[i+1][j+1], grid[i][j+1]]
            out.append((q, color))
            if mirror:
                out.append(([(x, -y, z) for x, y, z in q], color))
    return out


def paint(drawing, facets, view, box, lim=None):
    """Draws the facets into box = (x, y, w, h) at equal scale; returns the mapping used."""
    pts = [view.flat(p) for q, _ in facets for p in q]
    x0, x1 = (min(p[0] for p in pts), max(p[0] for p in pts)) if not lim else lim[0]
    y0, y1 = (min(p[1] for p in pts), max(p[1] for p in pts)) if not lim else lim[1]
    bx, by, bw, bh = box
    k = min(bw/(x1-x0), bh/(y1-y0))
    ox, oy = bx + (bw - k*(x1-x0))/2, by + (bh + k*(y1-y0))/2

    def px(p):
        a, b = view.flat(p)
        return ox + k*(a-x0), oy - k*(b-y0)
    items = []
    for q, color in facets:
        n = cross(sub(q[2], q[0]), sub(q[3], q[1]))
        m = norm(n)
        if m < 1e-14:
            continue
        if dot(n, view.eye) < 0:                 # light the side that is seen
            n = tuple(-c for c in n)
        shade = 0.45 + 0.55*max(0.0, dot(n, view.light)/m)
        rgb = "#%02x%02x%02x" % tuple(min(255, int(c*shade)) for c in color)
        depth = sum(dot(p, view.eye) for p in q)/4
        items.append((depth, rgb, [px(p) for p in q]))
    items.sort(key=lambda a: a[0])
    for _, rgb, q in items:
        drawing.add('<polygon points="%s" fill="%s" stroke="%s" stroke-width="0.6"/>'
                    % (" ".join("%.1f,%.1f" % p for p in q), rgb, rgb))
    return px
