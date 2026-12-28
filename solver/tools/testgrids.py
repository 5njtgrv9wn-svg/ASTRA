#!/usr/bin/python3
"""Small structured test meshes for the solver, in the format of PLAN.md section 5.4.

  testgrids.py box   --out DIR [--cells 8 8 8] [--wavy A] [--stretch R] [--two-d]
  testgrids.py plate --out DIR [--cells 34 | 68 | 136 | 272]
  testgrids.py bump  --out DIR [--cells 48 16] [--wall]
  testgrids.py naca0012 --out DIR [--airfoil 192] [--wake 32] [--nj 64] [--radius 20] [--first 1e-5]
  testgrids.py split --grid DIR --out DIR [--blocks 4 | --cut b:axis:index ...]
                     [--orient "2:-i,-j,k" ... | --random SEED]

DIR receives grid.x, grid.nmf and grid.json. Standard library only.
"""
import argparse, itertools, json, math, os, random, struct, subprocess, sys
from array import array

if sys.byteorder != "little":
    raise SystemExit("little-endian machine expected")

# face number -> (constant axis, at max end?, primary axis, secondary axis); axes i, j, k = 0, 1, 2
FACES = {1: (2, 0, 0, 1), 2: (2, 1, 0, 1), 3: (0, 0, 1, 2), 4: (0, 1, 1, 2), 5: (1, 0, 2, 0), 6: (1, 1, 2, 0)}
KMIN, KMAX, IMIN, IMAX, JMIN, JMAX = 1, 2, 3, 4, 5, 6


class Block:
    """dims in points; x, y, z are flat arrays with i fastest."""
    def __init__(self, dims, xyz=None):
        self.dims = tuple(dims)
        n = dims[0] * dims[1] * dims[2]
        self.xyz = xyz or [array("d", bytes(8 * n)) for _ in range(3)]

    def id(self, i, j, k):
        return i + self.dims[0] * (j + self.dims[1] * k)

    def set(self, i, j, k, p):
        n = self.id(i, j, k)
        for c in range(3):
            self.xyz[c][n] = p[c] + 0.0   # + 0.0 turns -0.0 into 0.0, so joins stay bit-identical

    def get(self, i, j, k):
        n = self.id(i, j, k)
        return self.xyz[0][n], self.xyz[1][n], self.xyz[2][n]

    def cells(self):
        return [d - 1 for d in self.dims]


class Side:
    """Point ranges start at 1 and may decrease."""
    def __init__(self, block, face, s1, e1, s2, e2):
        self.v = (block, face, s1, e1, s2, e2)


class Patch:
    def __init__(self, kind, a, b=None, swap=False, name=None):
        self.kind, self.a, self.b, self.swap, self.name = kind, a, b, swap, name


def full(blocks, b, face):
    _, _, p, s = FACES[face]
    d = blocks[b - 1].dims
    return Side(b, face, 1, d[p], 1, d[s])


# ---------------------------------------------------------------- writing

def cell_volume(b, i, j, k):
    """Same formula a finite-volume solver uses: closed sum of (face centre . face area) / 3."""
    c = [b.get(i + (n & 1), j + (n >> 1 & 1), k + (n >> 2 & 1)) for n in range(8)]
    o = c[0]
    c = [(p[0] - o[0], p[1] - o[1], p[2] - o[2]) for p in c]
    v = 0.0
    # corners of each face, ordered so that d1 x d2 points out of the cell
    for q in ((0, 4, 6, 2), (1, 3, 7, 5), (0, 1, 5, 4), (2, 6, 7, 3), (0, 2, 3, 1), (4, 5, 7, 6)):
        p0, p1, p2, p3 = (c[n] for n in q)
        ax, ay, az = p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2]
        bx, by, bz = p3[0] - p1[0], p3[1] - p1[1], p3[2] - p1[2]
        v += ((p0[0] + p1[0] + p2[0] + p3[0]) * (ay * bz - az * by)
              + (p0[1] + p1[1] + p2[1] + p3[1]) * (az * bx - ax * bz)
              + (p0[2] + p1[2] + p2[2] + p3[2]) * (ax * by - ay * bx))
    return v / 24.0


def git_commit():
    here = os.path.dirname(os.path.abspath(__file__))
    r = subprocess.run(["git", "-C", here, "rev-parse", "--short", "HEAD"], stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL, universal_newlines=True)
    return r.stdout.strip() if r.returncode == 0 else None


def write_nmf(path, blocks, patches, title):
    with open(path, "w") as f:
        f.write("# Neutral map file, %s\n# Block IDIM JDIM KDIM\n%d\n\n" % (title, len(blocks)))
        for n, b in enumerate(blocks):
            f.write("%d %d %d %d\n" % ((n + 1,) + b.dims))
        f.write("\n# Type B1 F1 S1 E1 S2 E2 [B2 F2 S1 E1 S2 E2 Swap]\n")
        for p in patches:
            line = p.kind + " " + " ".join(map(str, p.a.v))
            if p.b:
                line += " " + " ".join(map(str, p.b.v)) + (" TRUE" if p.swap else " FALSE")
            f.write(line + "\n")


def write_grid(out, case, level, blocks, patches, first=None, growth=None, extra=None):
    vmin = math.inf
    for n, b in enumerate(blocks):
        ci, cj, ck = b.cells()
        v = min(cell_volume(b, i, j, k) for k in range(ck) for j in range(cj) for i in range(ci))
        if not v > 0:
            raise SystemExit("block %d has a cell of volume %g; nothing written" % (n + 1, v))
        vmin = min(vmin, v)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "grid.x"), "wb") as f:
        f.write(struct.pack("<i", len(blocks)))
        for b in blocks:
            f.write(struct.pack("<3i", *b.dims))
        for b in blocks:
            for c in b.xyz:
                c.tofile(f)
    write_nmf(os.path.join(out, "grid.nmf"), blocks, patches, "%s %s" % (case, level))
    cells = [b.cells() for b in blocks]
    info = {"case": case, "level": level, "cells_per_block": cells,
            "total_cells": sum(a * b * c for a, b, c in cells),
            "first_cell_height": first, "largest_growth_ratio": growth,
            "quality": {"min_volume": vmin},
            "wall_names": [p.name or "wall" for p in patches if p.kind == "WALL"],
            "git_commit": git_commit(), "generator": "solver/tools/testgrids.py"}
    info.update(extra or {})
    with open(os.path.join(out, "grid.json"), "w") as f:
        json.dump(info, f, indent=1)
        f.write("\n")
    print("%s: %d block(s), %d cells, smallest volume %.3e" % (out, len(blocks), info["total_cells"], vmin))


# ---------------------------------------------------------------- spacing

def geometric(length, first, n):
    """n+1 points from 0 to length, constant growth, first spacing given. Returns (points, ratio)."""
    if abs(first * n - length) < 1e-12 * length:
        return [length * i / n for i in range(n + 1)], 1.0
    f = lambda e: first * math.expm1(n * e) / math.expm1(e) - length
    lo, hi = (1e-14, 1.0) if first * n < length else (-1.0, -1e-14)
    while n * hi > 600:
        hi *= 0.5
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    e = 0.5 * (lo + hi)
    s = [length * math.expm1(i * e) / math.expm1(n * e) for i in range(n + 1)]
    s[0], s[-1] = 0.0, length
    return s, math.exp(e)


def growth_of(s):
    d = [b - a for a, b in zip(s, s[1:])]
    return max(max(a / b, b / a) for a, b in zip(d, d[1:]))


def plane_block(ni, nj, point, k_along_minus_y):
    """One cell thick in y, from 0 to 1. point(i, j) -> (x, z)."""
    b = Block((ni, nj, 2))
    for k in range(2):
        y = float(1 - k if k_along_minus_y else k)
        for j in range(nj):
            for i in range(ni):
                x, z = point(i, j)
                b.set(i, j, k, (x, y, z))
    return b


def side_planes(blocks):
    return [Patch("Symmetry-Y", full(blocks, 1, KMIN)), Patch("Symmetry-Y", full(blocks, 1, KMAX))]


# ---------------------------------------------------------------- cases

def box(a):
    ci, cj, ck = a.cells
    L = a.size
    def axis(n, length):
        """symmetric stretching: spacing grows by a.stretch per cell toward the middle"""
        d = [a.stretch ** min(m, n - 1 - m) for m in range(n)]
        s, t = [0.0], 0.0
        for v in d:
            t += v
            s.append(t)
        return [length * v / t for v in s[:-1]] + [float(length)]
    w = 2 * math.pi
    if a.two_d:       # i along x, j along z, one cell along -y
        X, Z = axis(ci, L[0]), axis(cj, L[2])
        def pt(i, j):
            x, z = X[i], Z[j]
            p, q = x / L[0], z / L[2]
            return (x + a.wavy * L[0] * math.sin(w * p + 0.3) * math.sin(w * q + 0.5),
                    z + a.wavy * L[2] * math.sin(w * p + 0.7) * math.cos(w * q + 0.2))
        blocks = [plane_block(ci + 1, cj + 1, pt, True)]
        patches = [Patch("FARFIELD", full(blocks, 1, f)) for f in (IMIN, IMAX, JMIN, JMAX)] + side_planes(blocks)
    else:
        X, Y, Z = axis(ci, L[0]), axis(cj, L[1]), axis(ck, L[2])
        b = Block((ci + 1, cj + 1, ck + 1))
        for k in range(ck + 1):
            for j in range(cj + 1):
                for i in range(ci + 1):
                    x, y, z = X[i], Y[j], Z[k]
                    p, q, r = w * x / L[0], w * y / L[1], w * z / L[2]
                    b.set(i, j, k, (x + a.wavy * L[0] * math.sin(p + 0.3) * math.sin(q + 0.5) * math.cos(r + 0.1),
                                    y + a.wavy * L[1] * math.cos(p + 0.2) * math.sin(q + 0.4) * math.sin(r + 0.6),
                                    z + a.wavy * L[2] * math.sin(p + 0.7) * math.cos(q + 0.2) * math.sin(r + 0.9)))
        blocks = [b]
        patches = [Patch("FARFIELD", full(blocks, 1, f)) for f in range(1, 7)]
    write_grid(a.out, "box", a.level, blocks, patches)


PLATE = {34: 16, 68: 8, 136: 4, 272: 2}   # keep every n-th point of the 544 x 384 mesh


def plate_lines():
    """The 545 x 385-point lines all levels are taken from. Wall spacing 5e-7 as NASA's finest mesh.
    Leading-edge spacing 5e-4 is our choice; NASA's value was not looked up."""
    up, _ = geometric(0.33333, 5e-4, 96)
    down, _ = geometric(2.0, 5e-4, 448)
    z, _ = geometric(1.0, 5e-7, 384)
    return [-s for s in reversed(up)][:-1] + down, z


def plate(a):
    step = PLATE[a.cells]
    x, z = plate_lines()
    x, z = x[::step], z[::step]
    lead = x.index(0.0) + 1                      # point number of the leading edge
    blocks = [plane_block(len(x), len(z), lambda i, j: (x[i], z[j]), True)]
    patches = [Patch("SLIP_WALL", Side(1, JMIN, 1, 2, 1, lead)),
               Patch("WALL", Side(1, JMIN, 1, 2, lead, len(x)), name="plate"),
               Patch("INFLOW_TOTAL", full(blocks, 1, IMIN)),
               Patch("OUTFLOW_PRESSURE", full(blocks, 1, IMAX)),
               Patch("FARFIELD", full(blocks, 1, JMAX))] + side_planes(blocks)
    write_grid(a.out, "flat_plate", a.level or "%dx%d" % (a.cells, len(z) - 1), blocks, patches,
               z[1] - z[0], max(growth_of(x), growth_of(z)))


def bump(a):
    """Channel -1.5 < x < 1.5, height 0.8, bump 0.0625 exp(-25 x^2). Inviscid unless --wall."""
    ni, nj = a.cells
    if a.wall:
        s, g = geometric(1.0, a.first / 0.8, nj)
    else:
        s, g = [j / nj for j in range(nj + 1)], 1.0
    def pt(i, j):
        x = -1.5 + 3.0 * i / ni
        z0 = 0.0625 * math.exp(-25 * x * x)
        return x, z0 + (0.8 - z0) * s[j]
    blocks = [plane_block(ni + 1, nj + 1, pt, True)]
    patches = [Patch("WALL" if a.wall else "SLIP_WALL", full(blocks, 1, JMIN), name="bump"),
               Patch("SLIP_WALL", full(blocks, 1, JMAX)),
               Patch("INFLOW_TOTAL", full(blocks, 1, IMIN)),
               Patch("OUTFLOW_PRESSURE", full(blocks, 1, IMAX))] + side_planes(blocks)
    write_grid(a.out, "bump", a.level, blocks, patches, s[1] * 0.8, g)


def naca_z(x):
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return 0.594689181 * (0.298222773 * math.sqrt(x) - 0.127125232 * x - 0.357907906 * x ** 2
                          + 0.291984971 * x ** 3 - 0.105174606 * x ** 4)


def naca0012(a):
    """Algebraic C-mesh of straight rays. i: upper wake from the outflow end, upper side, leading edge,
    lower side, lower wake (same order as the mesh team). j away from the wall, k along +y."""
    if a.airfoil % 2:
        raise SystemExit("--airfoil must be even")
    half, nw, R = a.airfoil // 2, a.wake, a.radius
    xs = [0.5 * (1 + math.cos(math.pi * m / half)) for m in range(half + 1)]      # 1 -> 0
    xs[0], xs[-1] = 1.0, 0.0
    wake, gw = geometric(R, xs[0] - xs[1], nw)
    s, gn = geometric(R, a.first, a.nj)
    s = [v / R for v in s]
    # direction of each ray: mostly the surface normal, partly uniform, from 90 to 180 degrees
    def normal(x):
        if x <= 0.0:
            return math.pi
        x = min(x, 1.0)
        slope = 0.594689181 * (0.1491113865 / math.sqrt(x) - 0.127125232 - 0.715815812 * x
                               + 0.875954913 * x ** 2 - 0.420698424 * x ** 3)
        return math.pi / 2 + math.atan(slope)
    t0 = normal(1.0)
    ang = [math.pi / 2 * (1 + 0.7 * (normal(x) - t0) / (math.pi - t0) + 0.3 * m / half) for m, x in enumerate(xs)]
    upper = [((1.0 + w, 0.0), (1.0 + w, R)) for w in reversed(wake[1:])]
    for x, t in zip(xs, ang):
        upper.append(((x, naca_z(x)), (1.0 + R * math.cos(t), R * math.sin(t))))
    upper[nw] = ((1.0, 0.0), (1.0, R))
    upper[-1] = ((0.0, 0.0), (1.0 - R, 0.0))
    rays = upper + [((p[0], -p[1]), (q[0], -q[1])) for p, q in reversed(upper[:-1])]
    def pt(i, j):
        p, q = rays[i]
        return p[0] + s[j] * (q[0] - p[0]), p[1] + s[j] * (q[1] - p[1])
    n = len(rays)
    blocks = [plane_block(n, a.nj + 1, pt, False)]
    te = nw + 1
    patches = [Patch("ONE_TO_ONE", Side(1, JMIN, 1, 2, 1, te), Side(1, JMIN, 1, 2, n, n - nw), False),
               Patch("WALL", Side(1, JMIN, 1, 2, te, n - nw), name="airfoil")]
    patches += [Patch("FARFIELD", full(blocks, 1, f)) for f in (IMIN, IMAX, JMAX)] + side_planes(blocks)
    write_grid(a.out, "naca0012", a.level, blocks, patches, a.first, max(gw, gn))


# ---------------------------------------------------------------- split and rotate

def read_grid(folder):
    with open(os.path.join(folder, "grid.x"), "rb") as f:
        nb, = struct.unpack("<i", f.read(4))
        dims = [struct.unpack("<3i", f.read(12)) for _ in range(nb)]
        blocks = []
        for d in dims:
            xyz = []
            for _ in range(3):
                c = array("d")
                c.fromfile(f, d[0] * d[1] * d[2])
                xyz.append(c)
            blocks.append(Block(d, xyz))
    with open(os.path.join(folder, "grid.nmf")) as f:
        rows = [l.split("#")[0].replace("'", " ").replace('"', " ").split() for l in f]
    rows = [r for r in rows if r][1 + nb:]
    with open(os.path.join(folder, "grid.json")) as f:
        info = json.load(f)
    names = iter(info.get("wall_names", []))
    patches = []
    for r in rows:
        v = [int(t) for t in r[1:13] if t.lstrip("-").isdigit()]
        if r[0].upper() == "ONE_TO_ONE":
            patches.append(Patch("ONE_TO_ONE", Side(*v[:6]), Side(*v[6:12]), r[13].upper() in ("TRUE", "T", ".TRUE.")))
        else:
            patches.append(Patch(r[0], Side(*v[:6]), name=next(names, "wall") if r[0].upper() == "WALL" else None))
    return blocks, patches, info


class Piece:
    """Part lo..hi (points from 0) of source block src. axes[n] = (source axis, sign) of new axis n."""
    def __init__(self, src, lo, hi):
        self.src, self.lo, self.hi = src, list(lo), list(hi)
        self.axes = [(0, 1), (1, 1), (2, 1)]

    def dims(self):
        return tuple(self.hi[s] - self.lo[s] + 1 for s, _ in self.axes)

    def local(self, p):
        """source point index (from 0) -> new index (from 0)"""
        return [p[s] - self.lo[s] if g > 0 else self.hi[s] - p[s] for s, g in self.axes]


def parse_orient(text):
    axes = []
    for t in text.split(","):
        t = t.strip()
        axes.append(("ijk".index(t[-1]), -1 if t[0] == "-" else 1))
    return axes


def right_handed(axes):
    p = [s for s, _ in axes]
    if sorted(p) != [0, 1, 2]:
        return False
    parity = 1 if p in ([0, 1, 2], [1, 2, 0], [2, 0, 1]) else -1
    return parity * axes[0][1] * axes[1][1] * axes[2][1] > 0


def corners(face_box, piece_a, piece_b, to_b):
    """face_box = (lo, hi) in A source indices, flat in one axis. Returns (Side values a, b, swap)."""
    lo, hi = face_box
    A = [piece_a.local(lo), piece_a.local(hi)]
    lo2 = [min(p, q) for p, q in zip(*A)]
    hi2 = [max(p, q) for p, q in zip(*A)]
    def face_of(l, h, dims):
        flat = [n for n in range(3) if l[n] == h[n]]
        assert len(flat) == 1
        ax = flat[0]
        end = 0 if l[ax] == 0 else 1
        assert l[ax] in (0, dims[ax] - 1)
        return next(f for f, t in FACES.items() if t[0] == ax and t[1] == end)
    fa = face_of(lo2, hi2, piece_a.dims())
    _, _, p, s = FACES[fa]
    a_side = (fa, lo2[p] + 1, hi2[p] + 1, lo2[s] + 1, hi2[s] + 1)
    if piece_b is None:
        return a_side, None, False
    def move(q):          # new A index -> new B index
        src = [0, 0, 0]
        for n, (ax, g) in enumerate(piece_a.axes):
            src[ax] = piece_a.lo[ax] + q[n] if g > 0 else piece_a.hi[ax] - q[n]
        return piece_b.local(to_b(src))
    q0 = list(lo2)
    q1 = list(lo2); q1[p] = hi2[p]
    q2 = list(lo2); q2[s] = hi2[s]
    r0, r1, r2, r3 = move(q0), move(q1), move(q2), move(hi2)
    l = [min(u, v) for u, v in zip(r0, r3)]
    h = [max(u, v) for u, v in zip(r0, r3)]
    fb = face_of(l, h, piece_b.dims())
    _, _, bp, bs = FACES[fb]
    swap = r1[bp] == r0[bp]
    along_p, along_s = (r2, r1) if swap else (r1, r2)
    b_side = (fb, r0[bp] + 1, along_p[bp] + 1, r0[bs] + 1, along_s[bs] + 1)
    return a_side, b_side, swap


def side_box(side, dims):
    b, f, s1, e1, s2, e2 = side.v
    ax, end, p, s = FACES[f]
    lo, hi = [0] * 3, [0] * 3
    lo[ax] = hi[ax] = (dims[ax] - 1) * end
    lo[p], hi[p] = min(s1, e1) - 1, max(s1, e1) - 1
    lo[s], hi[s] = min(s2, e2) - 1, max(s2, e2) - 1
    return lo, hi


def join_map(p, dims):
    """Source point on the first side of join p -> source point on the second side."""
    _, fa, a1, ae1, a2, ae2 = p.a.v
    _, fb, b1, be1, b2, be2 = p.b.v
    axa, _, pa, sa = FACES[fa]
    axb, endb, pb, sb = FACES[fb]
    da, db = (1 if ae1 > a1 else -1), (1 if ae2 > a2 else -1)
    ea, eb = (1 if be1 > b1 else -1), (1 if be2 > b2 else -1)
    def go(q):
        u, v = (q[pa] + 1 - a1) * da, (q[sa] + 1 - a2) * db
        if p.swap:
            u, v = v, u
        r = [0, 0, 0]
        r[axb] = (dims[axb] - 1) * endb
        r[pb], r[sb] = b1 + ea * u - 1, b2 + eb * v - 1
        return r
    return go


def overlap(l1, h1, l2, h2):
    lo = [max(a, b) for a, b in zip(l1, l2)]
    hi = [min(a, b) for a, b in zip(h1, h2)]
    return (lo, hi) if sum(b > a for a, b in zip(lo, hi)) == 2 and all(b >= a for a, b in zip(lo, hi)) else None


def split_grid(blocks, patches, pieces):
    new_blocks = []
    for pc in pieces:
        src, d = blocks[pc.src], pc.dims()
        nb = Block(d)
        start = src.id(*[pc.lo[s] if g > 0 else pc.hi[s] for s, g in
                         sorted(pc.axes)])
        stride = [1, src.dims[0], src.dims[0] * src.dims[1]]
        si, sj, sk = [g * stride[s] for s, g in pc.axes]
        for c in range(3):
            out, inp, n = nb.xyz[c], src.xyz[c], 0
            for k in range(d[2]):
                for j in range(d[1]):
                    b = start + j * sj + k * sk
                    for i in range(d[0]):
                        out[n] = inp[b + i * si]
                        n += 1
        new_blocks.append(nb)
    out = []
    def emit(kind, box, ia, ib=None, to_b=None, name=None):
        a, b, swap = corners(box, pieces[ia], pieces[ib] if ib is not None else None, to_b)
        out.append(Patch(kind, Side(ia + 1, *a), Side(ib + 1, *b) if b else None, swap, name))
    for p in patches:
        A = p.a.v[0] - 1
        lo, hi = side_box(p.a, blocks[A].dims)
        go = join_map(p, blocks[p.b.v[0] - 1].dims) if p.b else None
        back = join_map(Patch(p.kind, p.b, p.a, p.swap), blocks[A].dims) if p.b else None
        for ia, pa in enumerate(pieces):
            if pa.src != A:
                continue
            part = overlap(lo, hi, pa.lo, pa.hi)
            if not part:
                continue
            if not p.b:
                emit(p.kind, part, ia, name=p.name)
                continue
            blo, bhi = side_box(p.b, blocks[p.b.v[0] - 1].dims)
            for ib, pb in enumerate(pieces):
                if pb.src != p.b.v[0] - 1:
                    continue
                other = overlap(blo, bhi, pb.lo, pb.hi)
                if not other:
                    continue
                u, v = back(other[0]), back(other[1])
                both = overlap(part[0], part[1], [min(m) for m in zip(u, v)], [max(m) for m in zip(u, v)])
                if both:
                    emit(p.kind, both, ia, ib, go)
    for ia, pa in enumerate(pieces):          # joins made by the cuts
        for ib, pb in enumerate(pieces):
            if ia == ib or pa.src != pb.src:
                continue
            for ax in range(3):
                if pa.hi[ax] == pb.lo[ax]:
                    both = overlap(pa.lo, pa.hi, pb.lo, pb.hi)
                    if both and both[0][ax] == both[1][ax]:
                        emit("ONE_TO_ONE", both, ia, ib, lambda q: q)
    return new_blocks, out


def cut_piece(pieces, n, ax, at):
    """at: point index from 0 in the piece"""
    p = pieces[n]
    c = p.lo[ax] + at
    if not (2 <= at <= p.hi[ax] - p.lo[ax] - 2):
        raise SystemExit("cut %d leaves fewer than 2 cells in block %d, axis %s" % (at, n + 1, "ijk"[ax]))
    q = Piece(p.src, p.lo, p.hi)
    q.lo[ax], p.hi[ax] = c, c
    pieces.append(q)


def split(a):
    blocks, patches, info = read_grid(a.grid)
    pieces = [Piece(n, (0, 0, 0), b.cells()) for n, b in enumerate(blocks)]
    for c in a.cut or []:
        b, ax, at = c.split(":")
        cut_piece(pieces, int(b) - 1, "ijk".index(ax), int(at))
    if a.blocks:
        while len(pieces) < a.blocks:
            size = lambda p: math.prod(h - l for l, h in zip(p.lo, p.hi))
            n = max(range(len(pieces)), key=lambda m: size(pieces[m]))
            d = [h - l for l, h in zip(pieces[n].lo, pieces[n].hi)]
            ax = d.index(max(d))
            m = a.multiple if d[ax] >= 4 * a.multiple else 1
            cut_piece(pieces, n, ax, d[ax] // 2 // m * m)
    for o in a.orient or []:
        b, t = o.split(":")
        pieces[int(b) - 1].axes = parse_orient(t)
    if a.random is not None:
        rng = random.Random(a.random)
        flat = all(b.dims[2] == 2 for b in blocks)
        choices = [list(zip(p, g)) for p in itertools.permutations(range(3)) for g in itertools.product((1, -1), repeat=3)]
        # 2-D meshes keep the one-cell direction as k, which DESIGN.md relies on
        choices = [c for c in choices if right_handed(c) and (not flat or c[2][0] == 2)]
        for p in pieces:
            p.axes = rng.choice(choices)
    for n, p in enumerate(pieces):
        if not right_handed(p.axes):
            raise SystemExit("block %d: that orientation is not right-handed" % (n + 1))
    nb, np = split_grid(blocks, patches, pieces)
    names = ",".join
    orient = [names(("-" if g < 0 else "") + "ijk"[s] for s, g in p.axes) for p in pieces]
    write_grid(a.out, info.get("case", "split"), info.get("level") or "split", nb, np, info.get("first_cell_height"),
               info.get("largest_growth_ratio"),
               {"split_from": os.path.abspath(a.grid), "orientation": orient,
                "piece_of": [{"block": p.src + 1, "first_point": [v + 1 for v in p.lo], "last_point": [v + 1 for v in p.hi]}
                             for p in pieces]})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="case", required=True)
    def add(name, fn, level=None):
        p = sub.add_parser(name)
        p.set_defaults(fn=fn)
        p.add_argument("--out", required=True)
        p.add_argument("--level", default=level)
        return p
    p = add("box", box, "test")
    p.add_argument("--cells", type=int, nargs=3, default=[8, 8, 8], help="with --two-d: along x, z and ignored")
    p.add_argument("--size", type=float, nargs=3, default=[1.0, 1.0, 1.0])
    p.add_argument("--wavy", type=float, default=0.0, help="amplitude as a fraction of the size, try 0.03")
    p.add_argument("--stretch", type=float, default=1.0, help="spacing ratio between neighbours, try 1.2")
    p.add_argument("--two-d", action="store_true")
    p = add("plate", plate)
    p.add_argument("--cells", type=int, choices=sorted(PLATE), default=68)
    p = add("bump", bump, "test")
    p.add_argument("--cells", type=int, nargs=2, default=[48, 16])
    p.add_argument("--wall", action="store_true", help="no-slip bump, clustered")
    p.add_argument("--first", type=float, default=1e-4)
    p = add("naca0012", naca0012, "test")
    p.add_argument("--airfoil", type=int, default=192)
    p.add_argument("--wake", type=int, default=32)
    p.add_argument("--nj", type=int, default=64)
    p.add_argument("--radius", type=float, default=20.0)
    p.add_argument("--first", type=float, default=1e-5)
    p = add("split", split)
    p.add_argument("--grid", required=True)
    p.add_argument("--blocks", type=int)
    p.add_argument("--cut", action="append", metavar="block:axis:cells", help="cut a block after that many cells; repeatable")
    p.add_argument("--multiple", type=int, default=4, help="automatic cuts at multiples of this many cells")
    p.add_argument("--orient", action="append", metavar="block:new i,j,k", help='for example "2:-i,-j,k"')
    p.add_argument("--random", type=int, metavar="SEED", help="random right-handed orientation for every block")
    a = ap.parse_args(argv)
    a.fn(a)


if __name__ == "__main__":
    main()
