"""Small standard-library helper for line plots and dimensioned drawings as SVG."""
import math
from xml.sax.saxutils import escape

INK, MUTED, GRID, BLUE = "#1a1a1a", "#555555", "#e3e3e3", "#2a78d6"


def ticks(lo, hi, about=6):
    """Round tick values inside [lo, hi]."""
    raw = (hi - lo)/about
    p = 10.0**math.floor(math.log10(raw))
    step = next(m*p for m in (1, 2, 5, 10) if m*p >= raw*(1 - 1e-9))
    return [round(i*step, 12) for i in range(math.ceil(lo/step - 1e-9),
                                            math.floor(hi/step + 1e-9) + 1)]


class Drawing:
    """Pixel coordinates, y down, white background."""
    def __init__(self, width, height, title=""):
        self.width, self.height, self.title = width, height, title
        self.items, self._clips = [], 0

    def add(self, item):
        self.items.append(item)

    def line(self, x1, y1, x2, y2, color=INK, width=1.5, dash=None):
        self.path([(x1, y1), (x2, y2)], color, width, dash)

    def path(self, pts, color=INK, width=2.0, dash=None, fill="none", clip=None):
        self.add('<polyline points="%s" fill="%s" stroke="%s" stroke-width="%g" '
                 'stroke-linejoin="round"%s%s/>' % (
                     " ".join("%.3f,%.3f" % p for p in pts), fill, color, width,
                     ' stroke-dasharray="%s"' % dash if dash else "",
                     ' clip-path="url(#%s)"' % clip if clip else ""))

    def dot(self, x, y, r=4.5, color=INK):
        self.add('<circle cx="%.3f" cy="%.3f" r="%g" fill="%s"/>' % (x, y, r, color))

    def text(self, x, y, s, size=18, anchor="start", color=INK, bold=False, rotate=None):
        self.add('<text x="%.2f" y="%.2f" font-size="%g" text-anchor="%s" fill="%s"%s%s>%s'
                 '</text>' % (x, y, size, anchor, color,
                              ' font-weight="600"' if bold else "",
                              ' transform="rotate(%g %.2f %.2f)"' % (rotate, x, y)
                              if rotate else "", escape(s)))

    def arrow(self, x1, y1, x2, y2, color=INK, width=1.5, both=False, head=11):
        """Arrow head at (x2, y2), and at the other end too if both is set."""
        self.line(x1, y1, x2, y2, color, width)
        a = math.atan2(y2-y1, x2-x1)
        for x, y, b in ((x2, y2, a),) + (((x1, y1, a + math.pi),) if both else ()):
            tip = [(x, y)] + [(x - head*math.cos(b+c), y - head*math.sin(b+c))
                              for c in (0.3, -0.3)]
            self.path(tip + tip[:1], color, 0.5, fill=color)

    def clip(self, x, y, w, h):
        self._clips += 1
        name = "clip%d" % self._clips
        self.add('<clipPath id="%s"><rect x="%g" y="%g" width="%g" height="%g"/></clipPath>'
                 % (name, x, y, w, h))
        return name

    def save(self, path):
        with open(path, "w", encoding="utf-8") as f:
            f.write('<svg xmlns="http://www.w3.org/2000/svg" width="%g" height="%g" '
                    'viewBox="0 0 %g %g" font-family="Helvetica, Arial, sans-serif">\n'
                    '<title>%s</title>\n<rect width="100%%" height="100%%" fill="#ffffff"/>\n'
                    % (self.width, self.height, self.width, self.height, escape(self.title)))
            f.write("\n".join(self.items) + "\n</svg>\n")


class Axes:
    """Plot area at pixel box (left, top, width, height) on a Drawing.

    equal=True widens one of the two ranges about its middle so that one unit has
    the same length in x and y. Call frame() first, then draw lines.
    """
    def __init__(self, drawing, box, xlim, ylim, equal=False):
        self.d, self.box = drawing, box
        left, top, w, h = box
        (x0, x1), (y0, y1) = xlim, ylim
        if equal:
            scale = min(w/(x1-x0), h/(y1-y0))
            cx, cy = 0.5*(x0+x1), 0.5*(y0+y1)
            x0, x1 = cx - 0.5*w/scale, cx + 0.5*w/scale
            y0, y1 = cy - 0.5*h/scale, cy + 0.5*h/scale
        self.xlim, self.ylim = (x0, x1), (y0, y1)
        self.sx, self.sy = w/(x1-x0), h/(y1-y0)
        self._clip = drawing.clip(left, top, w, h)

    def px(self, x, y):
        left, top, _, _ = self.box
        return (left + (x - self.xlim[0])*self.sx, top + (self.ylim[1] - y)*self.sy)

    def frame(self, title="", xlabel="", ylabel="", xticks=None, yticks=None, fmt="%g",
              grid=True, size=16):
        d, (left, top, w, h) = self.d, self.box
        for v in ticks(*self.xlim) if xticks is None else xticks:
            x = self.px(v, 0)[0]
            if grid:
                d.line(x, top, x, top+h, GRID, 1)
            d.line(x, top+h, x, top+h+6, MUTED, 1)
            d.text(x, top+h+8+size, fmt % v, size, "middle", MUTED)
        for v in ticks(*self.ylim, about=4) if yticks is None else yticks:
            y = self.px(0, v)[1]
            if grid:
                d.line(left, y, left+w, y, GRID, 1)
            d.line(left-6, y, left, y, MUTED, 1)
            d.text(left-10, y+0.35*size, fmt % v, size, "end", MUTED)
        d.path([(left, top), (left, top+h), (left+w, top+h)], MUTED, 1)
        if title:
            d.text(left, top-14, title, size+4, bold=True)
        if xlabel:
            d.text(left+w/2, top+h+14+2.2*size, xlabel, size, "middle")
        if ylabel:
            d.text(left-4.2*size, top+h/2, ylabel, size, "middle", rotate=-90)

    def line(self, pts, color=BLUE, width=2.5, dash=None, fill="none"):
        self.d.path([self.px(*p) for p in pts], color, width, dash, fill, self._clip)
