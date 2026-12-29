#!/usr/bin/env python3
"""separation.py GRID_DIR RUN_DIR: patches of reversed flow at the walls of a saved solution.
A wall face counts as reversed when its adjacent cell has negative axial velocity (u < 0).
This proxy can differ from the sign of tangential wall traction along the freestream.
Touching faces, also across mesh patches, form one region. Lengths are in reference chords. Prints the largest regions."""
import array, collections, json, math, os, struct, sys


class Grid:
    def __init__(self, folder):
        self.f = open(os.path.join(folder, "grid.x"), "rb")
        nb = struct.unpack("<i", self.f.read(4))[0]
        self.n = [struct.unpack("<3i", self.f.read(12)) for _ in range(nb)]
        self.o, p = [], 4 + 12 * nb
        for a in self.n:
            self.o.append(p); p += 24 * a[0] * a[1] * a[2]
        self.walls = []
        for l in open(os.path.join(folder, "grid.nmf")):
            w = l.split()
            if w and w[0] == "WALL":
                self.walls.append([int(x) for x in w[1:7]])
        self.cache = {}

    def points(self, b, layer_axis, layer):
        """All points of one index plane as {(i,j,k): (x,y,z)} access function."""
        key = (b, layer_axis, layer)
        if key not in self.cache:
            self.cache[key] = [plane(self.f, self.o[b] + 8 * d * self.n[b][0] * self.n[b][1] * self.n[b][2], self.n[b], layer_axis, layer, "d", 8) for d in range(3)]
        P, n = self.cache[key], self.n[b]
        def at(i):
            q = index(i, n, layer_axis)
            return (P[0][q], P[1][q], P[2][q])
        return at


def index(i, n, axis):
    return i[1] + n[1] * i[2] if axis == 0 else i[0] + n[0] * i[2] if axis == 1 else i[0] + n[0] * i[1]


def plane(f, start, n, axis, layer, code, size):
    """Values of one index plane (axis = layer) of a block stored with i fastest."""
    out = array.array(code)
    if axis == 2:
        f.seek(start + size * n[0] * n[1] * layer); out.frombytes(f.read(size * n[0] * n[1])); return out
    if axis == 1:
        for k in range(n[2]):
            f.seek(start + size * n[0] * (layer + n[1] * k)); out.frombytes(f.read(size * n[0]))
        return out
    f.seek(start); a = array.array(code); a.frombytes(f.read(size * n[0] * n[1] * n[2]))
    return a[layer::n[0]]


def faces(grid, run):
    """One record per wall face: wall number, p, q, centre, area, velocity of the first cell, corner points."""
    J = json.load(open(os.path.join(run, "fields.json"))); f = open(os.path.join(run, "fields.bin"), "rb"); out = []
    for w, (b, face, a1, a2, c1, c2) in enumerate(grid.walls):
        b -= 1; fixed = (face - 1) // 2; fixed = 2 if fixed == 0 else fixed - 1
        A, C = {2: (0, 1), 0: (1, 2), 1: (2, 0)}[fixed]
        n = grid.n[b]; m = [x - 1 for x in n]; low = face % 2 == 1
        X = grid.points(b, fixed, 0 if low else n[fixed] - 1)
        U = [plane(f, 4 * (v * J["cells"] + J["blocks"][b]["offset"]), m, fixed, 0 if low else m[fixed] - 1, "f", 4) for v in (1, 2, 3)]
        for q in range(c1 - 1, c2 - 1):
            for p in range(a1 - 1, a2 - 1):
                i = [0, 0, 0]; c = []
                for dp, dq in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    i[A], i[C] = p + dp, q + dq; c.append(X(i))
                d1 = [c[2][k] - c[0][k] for k in range(3)]; d2 = [c[3][k] - c[1][k] for k in range(3)]
                s = (d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2], d1[0] * d2[1] - d1[1] * d2[0])
                i[A], i[C] = p, q; h = index(i, m, fixed)
                out.append((w, p, q, tuple(sum(v[k] for v in c) / 4 for k in range(3)), math.sqrt(sum(x * x for x in s)) / 2, tuple(u[h] for u in U), c))
    return out


def regions(F):
    """Groups of touching reversed faces, largest area first."""
    bad = [n for n, r in enumerate(F) if r[5][0] < 0]; at = collections.defaultdict(list)
    for n in bad:
        for c in F[n][6]:
            at[tuple(round(x, 5) for x in c)].append(n)
    root = {n: n for n in bad}
    def find(n):
        while root[n] != n:
            root[n] = root[root[n]]; n = root[n]
        return n
    for l in at.values():
        for n in l[1:]:
            root[find(n)] = find(l[0])
    G = collections.defaultdict(list)
    for n in bad:
        G[find(n)].append(n)
    return sorted(G.values(), key=lambda g: -sum(F[n][4] for n in g))


def wing_root(grid, run):
    """The reversed corner at the wing root of the airplane (block 1, k = 1 at the fuselage, j = 1 at the wing).
    Upper side, as fractions of the local chord: length of the part wider than 0.25% on the wing and of the part higher than 0.25% on the fuselage, corner areas on both in chord squared, largest width on the wing, largest height on the fuselage, front end x/c, strongest reversed speed / U."""
    J = json.load(open(os.path.join(run, "fields.json"))); n = grid.n[0]; m = [x - 1 for x in n]
    if J["units"]["equations"] != "compressible" or grid.walls[0][:2] != [1, 1] or grid.walls[1][:2] != [1, 5]:
        raise SystemExit("not the airplane grid")
    f = open(os.path.join(run, "fields.bin"), "rb"); f.seek(4 * (J["cells"] + J["blocks"][0]["offset"])); u = array.array("f"); u.frombytes(f.read(4 * m[0] * m[1] * m[2]))
    wing, body = grid.points(0, 1, 0), grid.points(0, 2, 0); U = lambda i, j, k: u[i + m[0] * (j + m[1] * k)]
    x = [wing((i, 0, 0))[0] for i in range(m[0])]; le = min(range(m[0]), key=x.__getitem__); c = max(x) - x[le]; out = []
    for i in range(le):
        if x[i] < x[le] + 0.5 * c or x[i] > max(x) - 0.002 * c:                    # front half, and the blunt trailing edge itself
            continue
        k = j = 0
        while k < m[2] and U(i, 0, k) < 0: k += 1
        while j < m[1] and U(i, j, 0) < 0: j += 1
        low = min(U(i, a, b) for b in range(min(k+1, m[2])) for a in range(min(j+1, m[1])))
        out.append((x[i], math.dist(wing((i, 0, k)), wing((i, 0, 0))) / c, math.dist(body((i, j, 0)), body((i, 0, 0))) / c, low / J["units"]["speed"]))
    first = lambda side, limit=0.0025: (max(x) - min([r[0] for r in out if r[side] > limit] or [max(x)])) / c
    area = lambda side: sum((p[side] + q[side]) / 2 * abs(p[0] - q[0]) / c for p, q in zip(out, out[1:]))
    seen = [r[0] for r in out if r[1] > 1e-4]
    return {"chord": c, "length": first(1), "length_body": first(2), "area": area(1), "area_body": area(2), "width": max(r[1] for r in out), "height": max(r[2] for r in out),
            "front": (min(seen) - x[le]) / c if seen else None, "speed": -min(r[3] for r in out)}


def main():
    g = Grid(sys.argv[1]); F = faces(g, sys.argv[2]); names = json.load(open(os.path.join(sys.argv[1], "grid.json")))["wall_names"]
    print("%d wall faces, area %.3f, reversed %.5f" % (len(F), sum(r[4] for r in F), sum(r[4] for r in F if r[5][0] < 0)))
    for r in regions(F)[:15]:
        lo = [min(c[k] for n in r for c in F[n][6]) for k in range(3)]; hi = [max(c[k] for n in r for c in F[n][6]) for k in range(3)]
        area = collections.Counter()
        for n in r: area[names[F[n][0]]] += F[n][4]
        print("%5d faces  area %.6f  x %.4f..%.4f  y %.4f..%.4f  z %.4f..%.4f  %s" % (len(r), sum(area.values()), lo[0], hi[0], lo[1], hi[1], lo[2], hi[2], {k: round(v, 6) for k, v in area.items()}))
    if "crm" in sys.argv[1]:
        print("wing root:", wing_root(g, sys.argv[2]))


if __name__ == "__main__":
    main()
