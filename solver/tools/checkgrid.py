#!/usr/bin/python3
"""Independent checker for mesh folders (PLAN.md section 5.4). Shares no code with testgrids.py.

  checkgrid.py DIR [DIR ...]     exit code 0 only if every folder is good
  checkgrid.py --self-test       makes broken meshes on purpose; each must be rejected

Checks: file sizes and dimensions, finite points, positive volumes (also of tetrahedra), every boundary cell face covered
exactly once, joined points bit-identical (with Swap and reversed ranges), blocks on opposite sides of
each join, flat Symmetry-Y planes, and grid.json against the other two files.
"""
import json, math, os, shutil, struct, sys, tempfile
from array import array

ONE_SIDED = {"WALL", "SLIP_WALL", "FARFIELD", "SYMMETRY-Y", "INFLOW_TOTAL", "OUTFLOW_PRESSURE", "POLE_DIR1", "POLE_DIR2"}
FACE_NAME = {1: "kmin", 2: "kmax", 3: "imin", 4: "imax", 5: "jmin", 6: "jmax"}


class Bad(Exception):
    pass


def load_points(path):
    raw = open(path, "rb").read()
    if len(raw) < 4:
        raise Bad("grid.x is empty")
    nb = struct.unpack_from("<i", raw)[0]
    if not 1 <= nb <= 100000 or len(raw) < 4 + 12 * nb:
        raise Bad("grid.x: impossible number of blocks %d (record markers?)" % nb)
    dims = [struct.unpack_from("<iii", raw, 4 + 12 * n) for n in range(nb)]
    if any(min(d) < 2 for d in dims):
        raise Bad("grid.x: a block has fewer than 2 points in a direction: %s" % dims)
    want = 4 + 12 * nb + sum(24 * a * b * c for a, b, c in dims)
    if want != len(raw):
        raise Bad("grid.x has %d bytes, its dimensions need %d" % (len(raw), want))
    at, blocks = 4 + 12 * nb, []
    for a, b, c in dims:
        n = 8 * a * b * c
        xyz = []
        for _ in range(3):
            v = array("d")
            v.frombytes(raw[at:at + n])
            if sys.byteorder != "little":
                v.byteswap()
            if not all(map(math.isfinite, v)):
                raise Bad("grid.x: a coordinate is not a finite number")
            xyz.append(v)
            at += n
        blocks.append(xyz)
    return dims, blocks


def load_map(path, dims):
    lines = []
    for n, text in enumerate(open(path), 1):
        text = text.split("#")[0].replace("'", " ").replace('"', " ").split()
        if text:
            lines.append((n, text))
    try:
        nb = int(lines[0][1][0])
        listed = [tuple(int(t) for t in l[1]) for l in lines[1:1 + nb]]
    except (ValueError, IndexError):
        raise Bad("grid.nmf: cannot read the block list")
    if listed != [(n + 1,) + tuple(d) for n, d in enumerate(dims)]:
        raise Bad("grid.nmf: block sizes differ from grid.x")
    entries = []
    for n, t in lines[1 + nb:]:
        kind = t[0].upper()
        try:
            if kind == "ONE_TO_ONE":
                if len(t) != 14 or t[13].upper() not in ("TRUE", "FALSE"):
                    raise Bad("grid.nmf line %d: a join needs 12 numbers and TRUE or FALSE" % n)
                v = [int(s) for s in t[1:13]]
                entries.append((n, kind, v[:6], v[6:], t[13].upper() == "TRUE"))
            elif kind in ONE_SIDED:
                if len(t) != 7:
                    raise Bad("grid.nmf line %d: %s needs 6 numbers" % (n, t[0]))
                entries.append((n, kind, [int(s) for s in t[1:7]], None, False))
            else:
                raise Bad("grid.nmf line %d: unknown type %s" % (n, t[0]))
        except ValueError:
            raise Bad("grid.nmf line %d: not a whole number" % n)
    return entries


def face_grid(d, face):
    """points along (primary, secondary) and a function (p, s, depth), all from 0, -> flat point number"""
    I, J, K = d
    def num(i, j, k):
        return i + I * (j + J * k)
    if face == 1: return I, J, lambda p, s, q=0: num(p, s, q)
    if face == 2: return I, J, lambda p, s, q=0: num(p, s, K - 1 - q)
    if face == 3: return J, K, lambda p, s, q=0: num(q, p, s)
    if face == 4: return J, K, lambda p, s, q=0: num(I - 1 - q, p, s)
    if face == 5: return K, I, lambda p, s, q=0: num(s, q, p)
    if face == 6: return K, I, lambda p, s, q=0: num(s, J - 1 - q, p)
    raise Bad("face number %d" % face)


def steps(a, b):
    return range(a, b + 1) if b >= a else range(a, b - 1, -1)


def check_side(line, side, dims):
    b, f, s1, e1, s2, e2 = side
    if not 1 <= b <= len(dims):
        raise Bad("grid.nmf line %d: no block %d" % (line, b))
    if not 1 <= f <= 6:
        raise Bad("grid.nmf line %d: no face %d" % (line, f))
    np, ns, _ = face_grid(dims[b - 1], f)
    if not (1 <= s1 <= np and 1 <= e1 <= np and 1 <= s2 <= ns and 1 <= e2 <= ns):
        raise Bad("grid.nmf line %d: range outside face %s of block %d (%d x %d points)" % (line, FACE_NAME[f], b, np, ns))
    if s1 == e1 or s2 == e2:
        raise Bad("grid.nmf line %d: range has no cells" % line)


def volumes(d, xyz):
    """Smallest cell volume and its place, total, and the first cell with a negative tetrahedron.
    Volume: pyramids from corner 0 to the faces, each face averaged over its two diagonals (this equals the
    volume with bilinear faces). Tetrahedra: the cell cut into 6 around diagonal 0-6 and again around 1-7."""
    X, Y, Z = xyz
    I, J, K = d
    a, b = I, I * J
    corner = (0, 1, 1 + a, a, b, 1 + b, 1 + a + b, a + b)
    quads = ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (3, 7, 6, 2), (0, 4, 7, 3), (1, 2, 6, 5))   # outward
    tri = [t for p, q, r, s in quads for t in ((p, q, r), (p, r, s), (p, q, s), (q, r, s)) if 0 not in t]
    rings = ((0, 6, (1, 2, 3, 7, 4, 5), 1.0), (1, 7, (0, 3, 2, 6, 5, 4), -1.0))
    low, where, total, folded = math.inf, None, 0.0, None
    for k in range(K - 1):
        for j in range(J - 1):
            for i in range(I - 1):
                n = i + a * j + b * k
                x0, y0, z0 = X[n], Y[n], Z[n]
                p = [(X[n + c] - x0, Y[n + c] - y0, Z[n + c] - z0) for c in corner]
                v = 0.0
                for q, r, s in tri:
                    (ax, ay, az), (bx, by, bz), (cx, cy, cz) = p[q], p[r], p[s]
                    v += ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx)
                v /= 12
                total += v
                if v < low:
                    low, where = v, (i + 1, j + 1, k + 1)
                if folded:
                    continue
                for s, e, ring, sign in rings:
                    ox, oy, oz = p[s]
                    dx, dy, dz = p[e][0] - ox, p[e][1] - oy, p[e][2] - oz
                    r = [(p[m][0] - ox, p[m][1] - oy, p[m][2] - oz) for m in ring]
                    for m in range(6):
                        ux, uy, uz = r[m]
                        vx, vy, vz = r[(m + 1) % 6]
                        if sign * (dx * (uy * vz - uz * vy) + dy * (uz * vx - ux * vz) + dz * (ux * vy - uy * vx)) <= 0:
                            folded = (i + 1, j + 1, k + 1)
    return low, where, total, folded


def check(folder, quiet=False):
    """Returns a summary; raises Bad with the reason if the mesh breaks a rule."""
    for name in ("grid.x", "grid.nmf", "grid.json"):
        if not os.path.isfile(os.path.join(folder, name)):
            raise Bad("missing " + name)
    dims, blocks = load_points(os.path.join(folder, "grid.x"))
    entries = load_map(os.path.join(folder, "grid.nmf"), dims)

    cover = {(b, f): bytearray((face_grid(d, f)[0] - 1) * (face_grid(d, f)[1] - 1))
             for b, d in enumerate(dims, 1) for f in range(1, 7)}
    for line, kind, A, B, swap in entries:
        for side in (A, B) if B else (A,):
            check_side(line, side, dims)
            b, f, s1, e1, s2, e2 = side
            np = face_grid(dims[b - 1], f)[0] - 1
            c = cover[b, f]
            for s in range(min(s2, e2) - 1, max(s2, e2) - 1):
                for p in range(min(s1, e1) - 1, max(s1, e1) - 1):
                    if c[p + np * s]:
                        raise Bad("grid.nmf line %d: %s of block %d is covered twice" % (line, FACE_NAME[f], b))
                    c[p + np * s] = 1
    for (b, f), c in sorted(cover.items()):
        if not all(c):
            raise Bad("%s of block %d: %d cell faces are not covered" % (FACE_NAME[f], b, c.count(0)))

    low, total = math.inf, 0.0
    for n, d in enumerate(dims):
        v, where, t, bad = volumes(d, blocks[n])
        if not v > 0:
            raise Bad("block %d: cell %s has volume %g" % (n + 1, where, v))
        if bad:
            raise Bad("block %d: cell %s contains a negative tetrahedron" % (n + 1, bad))
        low, total = min(low, v), total + t

    joined = 0
    for line, kind, A, B, swap in entries:
        xa, (_, _, fa) = blocks[A[0] - 1], face_grid(dims[A[0] - 1], A[1])
        if kind == "SYMMETRY-Y":
            ys = [xa[1][fa(p - 1, s - 1)] for s in steps(A[4], A[5]) for p in steps(A[2], A[3])]
            if max(ys) - min(ys) > 1e-9:
                raise Bad("grid.nmf line %d: symmetry plane is not at constant y" % line)
        if not B:
            continue
        xb, (_, _, fb) = blocks[B[0] - 1], face_grid(dims[B[0] - 1], B[1])
        P, S, Q, R = steps(A[2], A[3]), steps(A[4], A[5]), steps(B[2], B[3]), steps(B[4], B[5])
        if (len(P), len(S)) != ((len(R), len(Q)) if swap else (len(Q), len(R))):
            raise Bad("grid.nmf line %d: the two sides have different numbers of points" % line)
        def pair(m, n, depth):
            return (fa(P[m] - 1, S[n] - 1, depth),
                    fb(Q[n] - 1, R[m] - 1, depth) if swap else fb(Q[m] - 1, R[n] - 1, depth))
        for n in range(len(S)):
            for m in range(len(P)):
                a, b = pair(m, n, 0)
                for c in range(3):
                    if struct.pack("<d", xa[c][a]) != struct.pack("<d", xb[c][b]):
                        raise Bad("grid.nmf line %d: joined points differ at primary %d, secondary %d: "
                                  "%r and %r" % (line, P[m], S[n], xa[c][a], xb[c][b]))
                joined += 1
        # The first cells of the two blocks must lie on opposite sides of the join.
        for n in range(len(S) - 1):
            for m in range(len(P) - 1):
                q = [pair(m + u, n + v, 0)[0] for u, v in ((0, 0), (1, 1), (1, 0), (0, 1))]
                d = [xa[c][q[1]] - xa[c][q[0]] for c in range(3)]
                e = [xa[c][q[3]] - xa[c][q[2]] for c in range(3)]
                nrm = (d[1] * e[2] - d[2] * e[1], d[2] * e[0] - d[0] * e[2], d[0] * e[1] - d[1] * e[0])
                side = [0.0, 0.0]
                for u, v in ((0, 0), (1, 1), (1, 0), (0, 1)):
                    a0, b0 = pair(m + u, n + v, 0)
                    a1, b1 = pair(m + u, n + v, 1)
                    side[0] += sum(nrm[c] * (xa[c][a1] - xa[c][a0]) for c in range(3))
                    side[1] += sum(nrm[c] * (xb[c][b1] - xb[c][b0]) for c in range(3))
                if side[0] * side[1] >= 0:
                    raise Bad("grid.nmf line %d: joined blocks overlap instead of touching" % line)

    try:
        info = json.load(open(os.path.join(folder, "grid.json")))
    except ValueError as e:
        raise Bad("grid.json: %s" % e)
    cells = sum((a - 1) * (b - 1) * (c - 1) for a, b, c in dims)
    walls = sum(kind == "WALL" for _, kind, _, _, _ in entries)
    if len(info.get("wall_names", [])) != walls:
        raise Bad("grid.json: %d wall_names for %d WALL lines" % (len(info.get("wall_names", [])), walls))
    for key in ("total_cells", "cells_total"):
        if key in info and info[key] != cells:
            raise Bad("grid.json: %s is %s, the mesh has %d" % (key, info[key], cells))
    kinds = {}
    for e in entries:
        kinds[e[1]] = kinds.get(e[1], 0) + 1
    result = {"blocks": len(dims), "cells": cells, "min_volume": low, "total_volume": total,
              "join_points": joined, "entries": kinds}
    if not quiet:
        print("OK   %s\n     %d block(s), %d cells, volume %.6g, smallest cell %.3e, %d matched join points\n     %s"
              % (folder, len(dims), cells, total, low, joined, ", ".join("%s %d" % k for k in sorted(kinds.items()))))
    return result


# ---------------------------------------------------------------- self-test

def _two_boxes(folder, overlapping=False):
    """Two 2x3x2-cell boxes side by side in x. The second has i along -y and j along +x, so Swap is needed:
    face imax of block 1 is (j, k); jmin of block 2 is (k, i), with i running against the first block's j."""
    os.makedirs(folder)
    b1 = [(i * 0.5, j / 3.0, k * 0.5) for k in range(3) for j in range(4) for i in range(3)]
    b2 = [(1.0 + j * 0.5, (3 - i) / 3.0, k * 0.5) for k in range(3) for j in range(3) for i in range(4)]
    if overlapping:           # second block lies on top of the first, still right-handed
        b2 = [(1.0 - j * 0.5, i / 3.0, k * 0.5) for k in range(3) for j in range(3) for i in range(4)]
    with open(folder + "/grid.x", "wb") as f:
        f.write(struct.pack("<7i", 2, 3, 4, 3, 4, 3, 3))
        for b in (b1, b2):
            for c in range(3):
                f.write(struct.pack("<%dd" % len(b), *[p[c] for p in b]))
    rows = ["ONE_TO_ONE 1 4 1 4 1 3 2 5 1 3 4 1 TRUE", "WALL 1 3 1 4 1 3", "FARFIELD 1 5 1 3 1 3", "FARFIELD 1 6 1 3 1 3",
            "FARFIELD 1 1 1 3 1 4", "FARFIELD 1 2 1 3 1 4", "FARFIELD 2 3 1 3 1 3", "FARFIELD 2 4 1 3 1 3",
            "FARFIELD 2 6 1 3 1 4", "FARFIELD 2 1 1 4 1 3", "FARFIELD 2 2 1 4 1 3"]
    if overlapping:
        rows[0] = "ONE_TO_ONE 1 4 1 4 1 3 2 5 1 3 1 4 TRUE"
    with open(folder + "/grid.nmf", "w") as f:
        f.write("# test\n2\n1 3 4 3\n2 4 3 3\n" + "\n".join(rows) + "\n")
    with open(folder + "/grid.json", "w") as f:
        json.dump({"total_cells": 24, "wall_names": ["wall"]}, f)


def self_test():
    top = tempfile.mkdtemp(prefix="checkgrid")
    failures, count = [], 0
    try:
        good = top + "/good"
        _two_boxes(good)
        r = check(good, quiet=True)
        if r["cells"] != 24 or abs(r["total_volume"] - 2) > 1e-12:
            failures.append("the good mesh gives %s" % r)

        def sub(old, new, name="grid.nmf"):
            def f(d):
                t = open(d + "/" + name).read()
                assert old in t, old
                open(d + "/" + name, "w").write(t.replace(old, new, 1))
            return f

        def point(n, value):      # n-th double of the file
            def f(d):
                with open(d + "/grid.x", "r+b") as h:
                    h.seek(28 + 8 * n)
                    h.write(struct.pack("<d", value))
            return f

        def tail(change):
            def f(d):
                raw = open(d + "/grid.x", "rb").read()
                open(d + "/grid.x", "wb").write(change(raw))
            return f

        def mirror(d):            # swap the sign of x everywhere: left-handed blocks
            raw = bytearray(open(d + "/grid.x", "rb").read())
            for start, n in ((0, 36), (108, 36)):
                for m in range(start, start + n):
                    v, = struct.unpack_from("<d", raw, 28 + 8 * m)
                    struct.pack_into("<d", raw, 28 + 8 * m, -v)
            open(d + "/grid.x", "wb").write(raw)

        broken = [
            ("last join bit changed", point(2, math.nextafter(1.0, 2.0) if hasattr(math, "nextafter") else 1.0 + 2 ** -52), "differ"),
            ("Swap flag wrong", sub("4 1 TRUE", "4 1 FALSE"), "different numbers"),
            ("reversal missing", sub("1 3 4 1 TRUE", "1 3 1 4 TRUE"), "differ"),
            ("face left open", sub("FARFIELD 2 6 1 3 1 4\n", ""), "not covered"),
            ("face partly open", sub("FARFIELD 2 6 1 3 1 4", "FARFIELD 2 6 1 3 1 3"), "not covered"),
            ("face covered twice", sub("WALL 1 3 1 4 1 3", "WALL 1 3 1 4 1 3\nFARFIELD 1 3 2 3 1 2"), "covered twice"),
            ("range too long", sub("FARFIELD 1 5 1 3 1 3", "FARFIELD 1 5 1 3 1 4"), "outside"),
            ("empty range", sub("FARFIELD 1 5 1 3 1 3", "FARFIELD 1 5 1 3 2 2"), "no cells"),
            ("unknown type", sub("WALL", "WALLS"), "unknown type"),
            ("no such block", sub("FARFIELD 2 6", "FARFIELD 3 6"), "no block"),
            ("block size differs", sub("2 4 3 3", "2 3 4 3"), "block sizes"),
            ("folded cell", point(13, 1.7), "tetrahedron"),
            ("cell inside out", point(13, 9.0), "volume"),
            ("left-handed", mirror, "volume"),
            ("not a number", point(5, math.nan), "finite"),
            ("file cut short", tail(lambda r: r[:-8]), "bytes"),
            ("Fortran record markers", tail(lambda r: struct.pack("<i", 4) + r[:4] + struct.pack("<i", 4) + r[4:]), ""),
            ("curved symmetry plane", sub("FARFIELD 1 1", "Symmetry-Y 1 1"), "constant y"),
            ("wall names missing", sub('["wall"]', "[]", "grid.json"), "wall_names"),
            ("wrong cell count", sub("24", "25", "grid.json"), "total_cells"),
            ("no grid.json", lambda d: os.remove(d + "/grid.json"), "missing"),
        ]
        broken.append(("blocks overlap", None, "overlap"))
        for name, change, reason in broken:
            d = top + "/" + name.replace(" ", "_")
            if change:
                shutil.copytree(good, d)
                change(d)
            else:
                _two_boxes(d, overlapping=True)
            count += 1
            try:
                check(d, quiet=True)
                failures.append("accepted a broken mesh: " + name)
            except Bad as e:
                if reason not in str(e):
                    failures.append("%s: rejected for another reason: %s" % (name, e))
    finally:
        shutil.rmtree(top)
    return count, failures


def main(args):
    if args == ["--self-test"]:
        n, bad = self_test()
        print("\n".join(bad) if bad else "self-test passed: 1 good mesh accepted, %d broken meshes rejected" % n)
        return 1 if bad else 0
    if not args or args[0].startswith("-"):
        print(__doc__)
        return 2
    code = 0
    for d in args:
        try:
            check(d)
        except Bad as e:
            print("BAD  %s\n     %s" % (d, e))
            code = 1
    return code


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
