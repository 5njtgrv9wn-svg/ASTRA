#!/usr/bin/python3
"""Figures as SVG files, standard library only. Reference data are symbols, our results are lines.

  plots.py run RUN_DIR --out DIR [--grid GRID_DIR] [--prefix NAME] [--window x0 x1 z0 z1]
           [--cp-ref FILE.csv] [--cf-ref FILE.csv]
  plots.py trend --out FILE.svg --y cd --ours CELLS,VALUE ... [--ref FILE.csv]

`run` draws what the run folder holds: residuals, forces, surface pressure and friction, and coloured
maps of the flow (2-D runs, needs --grid). Missing files are named, never replaced by made-up curves.
File formats: as written by solver/core/run.cpp.
"""
import argparse, base64, csv, json, math, os, struct, sys, zlib
from array import array
from html import escape

INK, SOFT, GRID, PAPER = "#191919", "#666666", "#e4e4e4", "#ffffff"
# Fixed order, checked for colour-blind separation; dash patterns repeat the distinction without colour.
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17"]
DASH = ["", "9 4", "2 4", "12 4 2 4", "5 3", "14 5"]
BLUES = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
DIVERGING = ["#0e3d7e", "#2370cd", "#6aabf1", "#efefef", "#f08a80", "#d13a3b", "#7d1414"]
FONT = "font-family=\"-apple-system, 'Helvetica Neue', Arial, sans-serif\""


# ---------------------------------------------------------------- axes

def nice_step(span, n=6):
    raw = span / n
    mag = 10.0 ** math.floor(math.log10(raw))
    return next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw * 0.999)


def label_number(v, step):
    if abs(v) < 1e-12 * max(1.0, abs(step)):
        v = 0.0
    if max(abs(v), step) >= 1e6 or (0 < step < 1e-5):
        return "%.4g" % v
    digits = max(0, -int(math.floor(math.log10(step) + 1e-9)))
    if abs(step * 10 ** digits - round(step * 10 ** digits)) > 1e-6:
        digits += 1
    return ("{:,.%df}" % digits).format(v).replace("-", "\u2212")


def power(e):
    return "10" + "".join("⁻" if c == "-" else "⁰¹²³⁴⁵⁶⁷⁸⁹"[int(c)] for c in str(e))


class Axis:
    def __init__(self, values, log=False, limits=None, flip=False, tight=False):
        values = [v for v in values if math.isfinite(v) and (v > 0 or not log)]
        if limits is None and not values:
            raise ValueError("nothing to plot")
        lo, hi = limits or (min(values), max(values))
        self.log, self.flip = log, flip
        if log:
            a, b = math.log10(lo), math.log10(hi)
            if limits is None and not tight:
                a, b = math.floor(a + 1e-9), math.ceil(b - 1e-9)
            if b - a < 1e-9:
                a, b = a - 0.5, b + 0.5
            if tight and limits is None:
                a, b = a - 0.06 * (b - a), b + 0.06 * (b - a)
            self.lo, self.hi = a, b
            every = max(1, math.ceil((b - a) / 8))
            self.ticks = [(e, power(e)) for e in range(math.ceil(a - 1e-9), math.floor(b + 1e-9) + 1, every)]
            if self.ticks and self.ticks[0][0] >= 0 and self.ticks[-1][0] <= 6:
                self.ticks = [(e, "{:,d}".format(10 ** e)) for e, _ in self.ticks]
            if len(self.ticks) < 2:      # less than two decades: label 1, 2, 5
                self.ticks = [(math.log10(m * 10.0 ** e), "{:,g}".format(m * 10.0 ** e))
                              for e in range(math.floor(a), math.ceil(b) + 1) for m in (1, 2, 5)
                              if a - 1e-9 <= math.log10(m * 10.0 ** e) <= b + 1e-9]
        else:
            if hi - lo < 1e-9 * max(abs(hi), abs(lo), 1e-30):
                pad = 0.05 * abs(hi) or 1.0
                lo, hi = lo - pad, hi + pad
            step = nice_step(hi - lo)
            if limits is None and not tight:
                lo, hi = math.floor(lo / step + 1e-9) * step, math.ceil(hi / step - 1e-9) * step
            self.lo, self.hi = lo, hi
            n0, n1 = math.ceil(lo / step - 1e-9), math.floor(hi / step + 1e-9)
            self.ticks = [(n * step, label_number(n * step, step)) for n in range(n0, n1 + 1)]

    def at(self, v):
        """0..1 along the axis, or None if it cannot be drawn"""
        if v is None or not math.isfinite(v) or (self.log and v <= 0):
            return None
        return self.place(math.log10(v) if self.log else v)

    def place(self, t):
        f = (t - self.lo) / (self.hi - self.lo)
        return 1 - f if self.flip else f


def text_width(s, size):
    return 0.6 * size * len(s)


class Frame:
    """Title, axes and grid; plot area in pixels is x0..x1, y0 (top)..y1 (bottom)."""
    def __init__(self, title, xlabel, ylabel, xaxis, yaxis, width=860, height=520, subtitle="", legend_rows=0, right=28):
        self.w, self.h, self.X, self.Y = width, height, xaxis, yaxis
        widest = max([text_width(t, 13) for _, t in yaxis.ticks] + [20])
        self.x0, self.x1 = 48 + widest, width - right
        self.y0, self.y1 = 44 + (20 if subtitle else 0) + 24 * legend_rows + 8, height - 58
        self.legend_y = 44 + (20 if subtitle else 0) + 12
        o = self.out = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d" role="img" '
                        'aria-label="%s" %s>' % (width, height, width, height, escape(title, True), FONT),
                        '<rect width="100%%" height="100%%" fill="%s"/>' % PAPER,
                        '<text x="16" y="28" font-size="17" font-weight="600" fill="%s">%s</text>' % (INK, escape(title))]
        if subtitle:
            o.append('<text x="16" y="48" font-size="13" fill="%s">%s</text>' % (SOFT, escape(subtitle)))
        for t, s in xaxis.ticks:
            x = self.x0 + xaxis.place(t) * (self.x1 - self.x0)
            o.append('<path d="M%.1f %.1fV%.1f" stroke="%s"/>' % (x, self.y0, self.y1, GRID))
            o.append('<text x="%.1f" y="%.1f" font-size="13" fill="%s" text-anchor="middle">%s</text>' % (x, self.y1 + 20, SOFT, s))
        for t, s in yaxis.ticks:
            y = self.y1 - yaxis.place(t) * (self.y1 - self.y0)
            o.append('<path d="M%.1f %.1fH%.1f" stroke="%s"/>' % (self.x0, y, self.x1, GRID))
            o.append('<text x="%.1f" y="%.1f" font-size="13" fill="%s" text-anchor="end">%s</text>' % (self.x0 - 8, y + 4.5, SOFT, s))
        o.append('<path d="M%.1f %.1fH%.1f" stroke="#9a9a9a"/>' % (self.x0, self.y1, self.x1))
        o.append('<text x="%.1f" y="%.1f" font-size="14" fill="%s" text-anchor="middle">%s</text>'
                 % ((self.x0 + self.x1) / 2, height - 14, INK, escape(xlabel)))
        ym = (self.y0 + self.y1) / 2
        o.append('<text x="20" y="%.1f" font-size="14" fill="%s" text-anchor="middle" transform="rotate(-90 20 %.1f)">%s</text>'
                 % (ym, INK, ym, escape(ylabel)))

    def xy(self, x, y):
        a, b = self.X.at(x), self.Y.at(y)
        if a is None or b is None:
            return None
        return self.x0 + a * (self.x1 - self.x0), self.y1 - b * (self.y1 - self.y0)

    def warn(self, text):
        self.out.append('<text x="%.1f" y="28" font-size="13" font-weight="600" fill="#b00020" text-anchor="end">%s</text>'
                        % (self.w - 16, escape(text)))

    def save(self, path):
        folder = os.path.dirname(os.path.abspath(path))
        os.makedirs(folder, exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            f.write("\n".join(self.out + ["</svg>\n"]))
        return path


def marker(x, y, n, color, tip=""):
    """hollow symbols of different shape, so reference sets differ without colour"""
    style = 'fill="%s" stroke="%s" stroke-width="2"' % (PAPER, color)
    r = 4.5
    shape = ['<circle cx="%.1f" cy="%.1f" r="%.1f" %s>' % (x, y, r, style),
             '<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" %s>' % (x - r, y - r, 2 * r, 2 * r, style),
             '<path d="M%.1f %.1fl%.1f %.1fh%.1fz" %s>' % (x, y - r - 1, r + 1, 2 * r, -2 * r - 2, style)][n % 3]
    return shape + "<title>%s</title></%s>" % (escape(tip), shape[1:].split(" ")[0])


def thin_out(points, most=1500):
    """keeps the lowest and highest value of each group, so spikes survive"""
    if len(points) <= most:
        return points
    n = math.ceil(2 * len(points) / most)
    out = []
    for a in range(0, len(points), n):
        g = points[a:a + n]
        ok = [m for m in range(len(g)) if g[m][1] is not None and math.isfinite(g[m][1])]
        if len(ok) < len(g):
            out.append((g[0][0], None))
        out += [g[m] for m in sorted({min(ok, key=lambda m: g[m][1]), max(ok, key=lambda m: g[m][1])})] if ok else []
    if out[-1] != points[-1]:
        out.append(points[-1])
    return out


def line_chart(path, title, xlabel, ylabel, lines=(), symbols=(), subtitle="", xlog=False, ylog=False, flip_y=False,
               limits=(), xlim=None, ylim=None, dots=False, tight_x=True):
    """lines and symbols: lists of (name, [(x, y), ...]); y None breaks a line. limits: [(name, value)] dashed."""
    data = [p for _, s in list(lines) + list(symbols) for p in s if p[1] is not None]
    X = Axis([p[0] for p in data], xlog, xlim, tight=xlog or tight_x)
    Y = Axis([p[1] for p in data] + [v for _, v in limits], ylog, ylim, flip_y)
    entries = [(n, "line", m) for m, (n, _) in enumerate(lines)] + [(n, "mark", m) for m, (n, _) in enumerate(symbols)]
    show = len(entries) > 1 or bool(symbols)
    rows, room = [[]], 0
    for e in entries if show else ():
        w = 46 + text_width(e[0], 13)
        if room + w > 800 and rows[-1]:
            rows.append([])
            room = 0
        rows[-1].append((16 + room, e))
        room += w
    F = Frame(title, xlabel, ylabel, X, Y, subtitle=subtitle, legend_rows=len(rows) if show else 0)
    ink = lambda kind, m: SERIES[m] if kind == "line" else INK if m == 0 else SOFT
    if len(lines) > len(SERIES):
        raise ValueError("at most %d lines in one figure; make several figures" % len(SERIES))
    for r, row in enumerate(rows if show else ()):
        y = F.legend_y + 24 * r
        for x, (name, kind, m) in row:
            if kind == "line":
                F.out.append('<path d="M%.1f %.1fh26" stroke="%s" stroke-width="2.5" stroke-dasharray="%s"/>' % (x, y - 4, SERIES[m], DASH[m]))
            else:
                F.out.append(marker(x + 13, y - 4, m, ink(kind, m)))
            F.out.append('<text x="%.1f" y="%.1f" font-size="13" fill="%s">%s</text>' % (x + 32, y + 0.5, INK, escape(name)))
    clip = "c%08x" % zlib.crc32(path.encode())
    F.out.append('<clipPath id="%s"><rect x="%.1f" y="%.1f" width="%.1f" height="%.1f"/></clipPath><g clip-path="url(#%s)">'
                 % (clip, F.x0 - 6, F.y0 - 6, F.x1 - F.x0 + 12, F.y1 - F.y0 + 12, clip))
    for name, v in limits:
        y = F.xy(10 ** X.lo if xlog else X.lo, v)[1]
        F.out.append('<path d="M%.1f %.1fH%.1f" stroke="%s" stroke-width="1.5" stroke-dasharray="6 4"/>' % (F.x0, y, F.x1, SOFT))
        F.out.append('<text x="%.1f" y="%.1f" font-size="12.5" fill="%s" text-anchor="end">%s</text>' % (F.x1 - 4, y - 6, SOFT, escape(name)))
    dropped = 0
    for m, (name, pts) in enumerate(lines):
        d, pen = [], "M"
        for x, y in thin_out(pts):
            q = F.xy(x, y)
            if q is None:
                dropped += y is not None
                pen = "M"
                continue
            d.append("%s%.1f %.1f" % (pen, q[0], q[1]))
            pen = "L"
        F.out.append('<path d="%s" fill="none" stroke="%s" stroke-width="2" stroke-linejoin="round" stroke-dasharray="%s"><title>%s</title></path>'
                     % ("".join(d), SERIES[m], DASH[m], escape(name)))
        if dots:
            for x, y in pts:
                q = F.xy(x, y)
                if q:
                    F.out.append('<circle cx="%.1f" cy="%.1f" r="4.5" fill="%s" stroke="%s" stroke-width="2"><title>%s: %g, %g</title></circle>'
                                 % (q[0], q[1], SERIES[m], PAPER, escape(name), x, y))
    for m, (name, pts) in enumerate(symbols):
        for x, y in pts:
            q = F.xy(x, y)
            if q:
                F.out.append(marker(q[0], q[1], m, ink("mark", m), "%s: %g, %g" % (name, x, y)))
    F.out.append("</g>")
    if dropped:
        F.warn("%d value%s not above zero or not a number: not drawn" % (dropped, "" if dropped == 1 else "s"))
    return F.save(path)


# ---------------------------------------------------------------- coloured maps

def mix(ramp, f):
    f = min(max(f, 0.0), 1.0) * (len(ramp) - 1)
    n = min(int(f), len(ramp) - 2)
    a, b = (tuple(int(c[m:m + 2], 16) for m in (1, 3, 5)) for c in (ramp[n], ramp[n + 1]))
    return tuple(int(round(p + (q - p) * (f - n))) for p, q in zip(a, b))


def png(width, height, pixels, palette):
    """indexed colours; index 0 (no cell here) is white"""
    def chunk(kind, body):
        return struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body))
    rows = b"".join(b"\0" + bytes(pixels[r * width:(r + 1) * width]) for r in range(height))
    return (b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 3, 0, 0, 0))
            + chunk(b"PLTE", b"".join(bytes(c) for c in [(255, 255, 255)] + palette))
            + chunk(b"IDAT", zlib.compress(rows, 6)) + chunk(b"IEND", b""))


def cell_map(path, title, blocks, label, window=None, subtitle="", levels=14, limits=None, center=None,
             xlabel="x (mesh units)", ylabel="z (mesh units)", equal=True):
    """blocks: list of (ni, nj, x, z, values): cells along i and j, point coordinates (ni+1)*(nj+1) with i
    fastest, one value per cell. Colours are bands; center (for example 0) gives a two-sided scale."""
    if window is None:
        window = (min(min(b[2]) for b in blocks), max(max(b[2]) for b in blocks),
                  min(min(b[3]) for b in blocks), max(max(b[3]) for b in blocks))
    wx0, wx1, wz0, wz1 = window
    cells, seen = [], []
    for ni, nj, x, z, val in blocks:
        if len(val) != ni * nj or len(x) != (ni + 1) * (nj + 1):
            raise ValueError("field and mesh sizes differ")
        for j in range(nj):
            for i in range(ni):
                a = i + (ni + 1) * j
                q = (a, a + 1, a + ni + 2, a + ni + 1)
                xs, zs = [x[n] for n in q], [z[n] for n in q]
                if max(xs) < wx0 or min(xs) > wx1 or max(zs) < wz0 or min(zs) > wz1:
                    continue
                v = val[i + ni * j]
                cells.append((xs, zs, v))
                if math.isfinite(v):
                    seen.append(v)
    if not seen:
        raise ValueError("no finite values inside the window")
    seen.sort()
    if limits is None:       # the outer 0.2% may saturate; the colour bar says so
        cut = len(seen) // 500
        limits = (seen[cut], seen[-1 - cut])
        if center is not None:
            r = max(abs(limits[0] - center), abs(limits[1] - center))
            limits = (center - r, center + r)
    lo, hi = limits
    if hi - lo < 1e-12 * max(1.0, abs(hi)):
        pad = 0.01 * abs(hi) or 0.01
        lo, hi = lo - pad, hi + pad
    step = nice_step(hi - lo, levels)
    n0 = math.floor(lo / step + 1e-6) if center is None else math.floor((lo - center) / step + 1e-6)
    n1 = math.ceil(hi / step - 1e-6) if center is None else math.ceil((hi - center) / step - 1e-6)
    base = (center or 0.0) + n0 * step
    nb = max(1, n1 - n0)
    ramp = BLUES if center is None else DIVERGING
    palette = [mix(ramp, (n + 0.5) / nb) for n in range(nb)] + [(255, 0, 255)]    # last: not a number

    width, height = 860, 520
    X, Y = Axis([], limits=(wx0, wx1)), Axis([], limits=(wz0, wz1))
    F = Frame(title, xlabel, ylabel, X, Y, width, height, subtitle, right=120)
    if equal:                # same scale on both axes: shrink one side of the plot area
        have = (F.x1 - F.x0) / (F.y1 - F.y0)
        want = (wx1 - wx0) / (wz1 - wz0)
        if want > have:
            height = int(max(300, height - (F.y1 - F.y0) + (F.x1 - F.x0) / want))
        else:
            width = int(max(420, width - (F.x1 - F.x0) + (F.y1 - F.y0) * want))
        F = Frame(title, xlabel, ylabel, X, Y, width, height, subtitle, right=120)
    pw, ph = int(2 * (F.x1 - F.x0)), int(2 * (F.y1 - F.y0))
    pix = bytearray(pw * ph)
    sx, sz = pw / (wx1 - wx0), ph / (wz1 - wz0)
    broken = 0
    for xs, zs, v in cells:
        if math.isfinite(v):
            color = 1 + min(nb - 1, max(0, int(math.floor((v - base) / step))))
        else:
            color, broken = nb + 1, broken + 1
        px = [(a - wx0) * sx - 0.5 for a in xs]
        pz = [(wz1 - a) * sz - 0.5 for a in zs]
        for r in range(max(0, math.ceil(min(pz))), min(ph - 1, math.floor(max(pz))) + 1):
            hit = []
            for n in range(4):
                z0, z1 = pz[n], pz[(n + 1) & 3]
                if (z0 <= r) != (z1 <= r):
                    x0 = px[n]
                    hit.append(x0 + (r - z0) / (z1 - z0) * (px[(n + 1) & 3] - x0))
            hit.sort()
            for a, b in zip(hit[::2], hit[1::2]):
                c0, c1 = max(0, math.ceil(a)), min(pw - 1, math.floor(b))
                if c1 >= c0:
                    pix[r * pw + c0:r * pw + c1 + 1] = bytes((color,)) * (c1 - c0 + 1)
    F.out.append('<image x="%.1f" y="%.1f" width="%.1f" height="%.1f" preserveAspectRatio="none" href="data:image/png;base64,%s"/>'
                 % (F.x0, F.y0, F.x1 - F.x0, F.y1 - F.y0, base64.b64encode(png(pw, ph, pix, palette)).decode()))
    bx, bh = F.x1 + 22, (F.y1 - F.y0 - 24) / nb
    F.out.append('<text x="%.1f" y="%.1f" font-size="13" fill="%s">%s</text>' % (bx, F.y0 + 8, INK, escape(label)))
    every = max(1, math.ceil(16 / bh))
    for n in range(nb):
        y = F.y1 - (n + 1) * bh
        F.out.append('<rect x="%.1f" y="%.1f" width="16" height="%.2f" fill="rgb(%d,%d,%d)"/>' % ((bx, y, bh + 0.3) + palette[n]))
    for n in range(0, nb + 1, every):
        F.out.append('<text x="%.1f" y="%.1f" font-size="12" fill="%s">%s</text>'
                     % (bx + 22, F.y1 - n * bh + 4, SOFT, label_number(base + n * step, step)))
    if broken:
        F.warn("%d cell%s without a valid number (magenta)" % (broken, "" if broken == 1 else "s"))
    return F.save(path)


# ---------------------------------------------------------------- run folders

def number(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return math.nan


def read_csv(path):
    """Columns by name; lines starting with # are skipped; numbers where possible, empty = nan."""
    with open(path, newline="") as f:
        rows = list(csv.reader((l for l in f if l.strip() and not l.lstrip().startswith("#")), skipinitialspace=True))
    if not rows:
        raise ValueError("%s has no header line" % path)
    head = [h.strip() for h in rows[0]]
    body = [r for r in rows[1:] if len(r) == len(head)]       # a run may be killed while writing its last line
    return {h: [r[n].strip() if h == "wall_name" else number(r[n]) for r in body] for n, h in enumerate(head)}


def pairs(x, y):
    return [(a, b if math.isfinite(b) else None) for a, b in zip(x, y) if math.isfinite(a)]


RESIDUALS = [("res_rho", "mass"), ("res_mom", "momentum"), ("res_energy", "energy"), ("res_k", "turbulence energy k"),
             ("res_omega", "turbulence frequency omega")]


def plot_history(run, out, prefix, name):
    h = read_csv(os.path.join(run, "history.csv"))
    made = []
    lines = [(label, pairs(h["iter"], h[c])) for c, label in RESIDUALS if c in h and any(v > 0 for v in h[c])]
    if lines:
        made.append((line_chart(os.path.join(out, prefix + "residuals.svg"), "How far the equations are from balance", "Iteration",
                                "Residual (dimensionless)", lines, subtitle=name, ylog=True),
                     "Residuals: the remaining imbalance in each equation. They should fall by at least four powers of ten, then stay flat."))
    for c, title, label in (("cl", "Lift during the calculation", "Lift coefficient CL (dimensionless)"),
                            ("cd", "Drag during the calculation", "Drag coefficient CD (dimensionless)")):
        if c in h and any(map(math.isfinite, h[c])):
            y = [v for v in h[c] if math.isfinite(v)]
            tail = y[len(y) // 5:] or y              # the first iterations may be far off; scale to the rest
            lo, hi = min(tail), max(tail)
            pad = max(0.15 * (hi - lo), 1e-3 * abs(hi), 1e-6)
            made.append((line_chart(os.path.join(out, prefix + c + "_history.svg"), title, "Iteration", label,
                                    [(c.upper(), pairs(h["iter"], h[c]))], subtitle=name, ylim=(lo - pad, hi + pad)),
                         title + ". A finished run ends in a flat line. The scale leaves out the first fifth of the run if it lies outside."))
    return made


def surface_lines(s, column):
    """One line per wall name, in file order, broken where the next point is not a neighbour."""
    lines = {}
    span = (max(s["x"]) - min(s["x"])) or 1.0
    last = {}
    for w, x, y, z, v in zip(s["wall_name"], s["x"], s["y"], s["z"], s[column]):
        pts = lines.setdefault(w, [])
        if w in last:
            p, gap = last[w]
            d = math.dist(p, (x, y, z))
            if d > 0.05 * span and d > 4 * gap:
                pts.append((x, None))
            last[w] = ((x, y, z), d)
        else:
            last[w] = ((x, y, z), math.inf)
        pts.append((x, v if math.isfinite(v) else None))
    return list(lines.items())


def reference(path, column):
    """Symbols from data/*.csv: x column named x, x_c or x/c."""
    d = read_csv(path)
    xs = next((c for c in ("x", "x_c", "x/c", "xc") if c in d), None)
    if xs is None or column not in d:
        raise ValueError("%s needs columns x and %s" % (path, column))
    return [(os.path.splitext(os.path.basename(path))[0].replace("_", " ") + " (reference)", pairs(d[xs], d[column]))]


def plot_surface(run, out, prefix, name, cp_ref=None, cf_ref=None):
    s = read_csv(os.path.join(run, "surface.csv"))
    if not s["x"]:
        return []
    if max(s["y"]) - min(s["y"]) > 1e-9:
        print("surface.csv is three-dimensional: section plots are not written yet")
        return []
    made = []
    for col, title, label, flip, ref, text in (
            ("cp", "Pressure along the surface", "Pressure coefficient Cp (dimensionless, negative up)", True, cp_ref,
             "Pressure along the wall. Negative values (suction) are drawn upward, as is usual for wings."),
            ("cf", "Friction along the surface", "Friction coefficient Cf (dimensionless)", False, cf_ref,
             "Friction of the air along the wall."),
            ("yplus", "Height of the first cell at the wall", "y+ (dimensionless)", False, None,
             "How well the thin layer at the wall is resolved. About 1 or less is needed.")):
        if col in s and any(map(math.isfinite, s[col])):
            lines = [(w + " (this solver)", p) for w, p in surface_lines(s, col)][:len(SERIES)]
            made.append((line_chart(os.path.join(out, prefix + col + ".svg"), title, "x (mesh units)", label, lines,
                                    reference(ref, col) if ref else (), subtitle=name, flip_y=flip), text))
    return made


def read_fields(run):
    """fields.json + fields.bin -> [((ni, nj, nk), {name: values, i fastest})].
    The file holds variable after variable, each over all blocks. Adds the drawn quantities:
    speed (relative to the free stream), cp, mach (compressible only) and mut_ratio (eddy / free-stream viscosity)."""
    with open(os.path.join(run, "fields.json")) as f:
        info = json.load(f)
    if info.get("type", "float32") != "float32" or not info.get("order", "variable, block").startswith("variable, block"):
        raise ValueError("fields.json describes a layout this script does not know")
    names, dims, a = info["variables"], [tuple(b["cells"]) for b in info["blocks"]], array("f")
    with open(os.path.join(run, "fields.bin"), "rb") as f:
        a.frombytes(f.read())
    total = sum(i * j * k for i, j, k in dims)
    if len(a) != len(names) * total:
        raise ValueError("fields.bin holds %d numbers, fields.json describes %d" % (len(a), len(names) * total))
    un, out, at = info["units"], [], 0
    speed, gamma, p_inf, compressible = un["speed"], un["gamma"], un["p_inf"], un["equations"] == "compressible"
    for d in dims:
        n = d[0] * d[1] * d[2]
        f = {v: a[m * total + at:m * total + at + n] for m, v in enumerate(names)}
        at += n
        size = [math.sqrt(u * u + v * v + w * w) for u, v, w in zip(f["u"], f["v"], f["w"])]
        f["speed"] = [v / speed for v in size]
        f["cp"] = [p / (0.5 * un["rho_inf"] * speed ** 2) for p in f["dp"]]
        f["mut_ratio"] = [v / un["mu_inf"] for v in f["mut"]]
        if compressible:
            c2 = [gamma * (p_inf + p) / r if r else math.nan for p, r in zip(f["dp"], f["rho"])]
            f["mach"] = [v / math.sqrt(c) if c > 0 else math.nan for v, c in zip(size, c2)]
        out.append((d, f))
    return out


FIELD_TEXT = {   # name: (title, colour-bar label, centre of a two-sided scale, caption)
    "mach": ("Flow speed as Mach number", "Mach", None, "Speed of the air divided by the speed of sound."),
    "cp": ("Pressure around the body", "Cp", 0.0, "Pressure compared with the undisturbed air: red is higher, blue is lower."),
    "speed": ("Flow speed", "U / U\u221e", None, "Speed of the air divided by the speed far away."),
    "mut_ratio": ("Extra mixing by turbulence", "\u03bct / \u03bc\u221e", None, "Eddy viscosity: the extra mixing by turbulence, as a multiple of the viscosity of the air far away."),
}


def plot_fields(run, grid, out, prefix, name, window=None):
    import checkgrid                   # its reader is independent of the solver
    dims, points = checkgrid.load_points(os.path.join(grid, "grid.x"))
    fields = read_fields(run)
    if [tuple(n - 1 for n in d) for d in dims] != [d for d, _ in fields]:
        raise ValueError("the fields do not belong to this mesh")
    if any(d[2] != 1 for d, _ in fields):
        print("fields are three-dimensional: only 2-D maps are drawn")
        return []
    if window is None:                 # around the walls, or everything
        window = body_window(run)
    # a very flat window would be a thin strip at equal scales
    equal = window is None or 0.1 < (window[3] - window[2]) / (window[1] - window[0]) < 10
    made = []
    for v, (title, label, center, text) in FIELD_TEXT.items():
        if v in fields[0][1] and not (v == "speed" and "mach" in fields[0][1]):
            blocks = [(d[0], d[1], p[0][:(d[0] + 1) * (d[1] + 1)], p[2][:(d[0] + 1) * (d[1] + 1)], f[v])
                      for (d, f), p in zip(fields, points)]
            made.append((cell_map(os.path.join(out, prefix + "map_" + v + ".svg"), title, blocks, label, window, name,
                                  center=center, equal=equal), text if equal else text + " Heights are stretched to show the thin layer at the wall."))
    return made


def body_window(run):
    try:
        s = read_csv(os.path.join(run, "surface.csv"))
        x0, x1, z0, z1 = min(s["x"]), max(s["x"]), min(s["z"]), max(s["z"])
    except (OSError, ValueError, KeyError):
        return None
    if z1 - z0 < 1e-9:                 # a flat plate: only the thin layer next to it is of interest
        return x0 - 0.1 * (x1 - x0), x1, z0, z0 + 0.025 * (x1 - x0)
    c, zc = x1 - x0, 0.5 * (z0 + z1)
    return x0 - 0.4 * c, x1 + 0.6 * c, zc - 0.6 * c, zc + 0.6 * c


def plot_run(run, out, grid=None, prefix="", name=None, window=None, cp_ref=None, cf_ref=None):
    """Draws everything the folder allows. Returns ([(file, caption)], [problems])."""
    if not name:
        name = os.path.relpath(run, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "runs"))
        name = os.path.basename(os.path.normpath(run)) if name.startswith("..") else name
    made, problems = [], []
    jobs = [("history.csv", lambda: plot_history(run, out, prefix, name)),
            ("surface.csv", lambda: plot_surface(run, out, prefix, name, cp_ref, cf_ref))]
    if grid:
        jobs.append(("fields.json", lambda: plot_fields(run, grid, out, prefix, name, window)))
    for needed, job in jobs:
        try:
            made += job()
        except FileNotFoundError as e:
            problems.append("%s: missing" % os.path.basename(e.filename or needed))
        except Exception as e:         # a half-written file must not stop the other figures
            problems.append("%s: %s" % (needed, e or type(e).__name__))
    return made, problems


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="what", required=True)
    p = sub.add_parser("run")
    p.add_argument("run")
    p.add_argument("--out", required=True)
    p.add_argument("--grid")
    p.add_argument("--prefix", default="")
    p.add_argument("--window", type=float, nargs=4)
    p.add_argument("--cp-ref")
    p.add_argument("--cf-ref")
    p = sub.add_parser("trend")
    p.add_argument("--out", required=True)
    p.add_argument("--y", required=True, help="column of the reference file: cl, cd, cf ...")
    p.add_argument("--ours", nargs="+", required=True, metavar="CELLS,VALUE")
    p.add_argument("--ref", help="CSV with columns cells and Y")
    p.add_argument("--title", default="Effect of mesh size")
    a = ap.parse_args(argv)
    if a.what == "run":
        made, problems = plot_run(a.run, a.out, a.grid, a.prefix, None, a.window, a.cp_ref, a.cf_ref)
        for f, _ in made:
            print("wrote", f)
        for q in problems:
            print("NOT DRAWN", q)
        return 1 if problems else 0
    ours = [tuple(float(v) for v in t.split(",")) for t in a.ours]
    ref = []
    if a.ref:
        d = read_csv(a.ref)
        ref = [(os.path.basename(a.ref)[:-4].replace("_", " ") + " (reference)", pairs(d["cells"], d[a.y]))]
    print("wrote", line_chart(a.out, a.title, "Number of cells", a.y.upper()[:1] + a.y[1:] + " (dimensionless)",
                              [("this solver", sorted(ours))], ref, xlog=True, dots=True))
    return 0


if __name__ == "__main__":
    sys.exit(main())
