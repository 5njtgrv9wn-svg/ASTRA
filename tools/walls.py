#!/usr/bin/env python3
"""Pack a checked ASTRA wall mesh and optional surface solutions in an offline WebGL 2 viewer."""
import argparse
from array import array
import base64
from contextlib import ExitStack
import csv
import json
import math
import mmap
from pathlib import Path
import struct
import sys

if __package__:
    from .memory import read_grid, require
    from .wall_geometry import face_metrics
else:
    from memory import read_grid, require
    from wall_geometry import face_metrics


def pack(values):
    require(values.itemsize == 4 and all(map(math.isfinite, values)),
            "viewer data must be finite and representable as float32")
    if sys.byteorder == "big":
        values.byteswap()
    return base64.b64encode(values).decode("ascii")


def read(folder, name):
    data = json.loads((folder/name).read_text(encoding="utf-8"))
    require(isinstance(data, dict), f"invalid {folder/name}")
    return data


def solution(folder, cells, stack):
    status, forces = (read(folder, name) for name in ("status.json", "forces.json"))
    fields = read(folder, "fields.json")
    require(status["cells"] == sum(map(math.prod, cells)) == fields["cells"]
            and status["blocks"] == len(cells)
            and [tuple(b["cells"]) for b in fields["blocks"]] == cells,
            f"{folder} volume grid dimensions differ")
    require(status["status"] in ("converged", "stalled") and status["status"] == forces["status"]
            and abs(status["alpha_deg"] - forces["alpha_deg"]) <= 1e-7,
            f"{folder} inconsistent status or angle")
    meta = {k: status[k] for k in ("case", "status", "iterations", "turbulence", "sst_a1",
                                    "alpha_deg", "limiter", "precision", "device")}
    meta["qcr"] = status.get("qcr")
    meta["flux"] = status.get("flux", "unrecorded")
    for k in ("cl", "cd", "cm"):
        meta[k] = forces["total"][k]
        require(math.isfinite(meta[k]), f"{folder} invalid {k}")
    table = csv.reader(stack.enter_context((folder/"surface.csv").open(encoding="utf-8", newline="")))
    require(next(table, None) == ["wall_name", "x", "y", "z", "cp", "cf", "yplus"],
            f"{folder} unexpected surface columns")
    return meta, table, array("f")


def patch_nodes(raw, offset, cells, ranges):
    # read_grid records the ghost and first cell on a WALL patch. The normal
    # is the only direction in which a half-open range includes a ghost.
    n, = (i for i,(a,b) in enumerate(ranges) if a < 0 or b > cells[i])
    p, q = (n+1) % 3, (n+2) % 3
    high = int(ranges[n][0] >= 0)
    ni, nj, nk = (v+1 for v in cells)
    volume = ni*nj*nk
    step = (1, ni, ni*nj)
    base = cells[n]*high*step[n]
    def point(k):
        return tuple(struct.unpack_from("<d", raw, offset+8*(k+t*volume))[0] for t in (0,1,2))

    u, v = ranges[p], ranges[q]
    wall, outer = [], []
    for j in range(v[0], v[1]+1):
        for i in range(u[0], u[1]+1):
            k = base + i*step[p] + j*step[q]
            wall.append(point(k))
            outer.append(point(k+(1-2*high)*step[n]))
    shape = (u[1]-u[0], v[1]-v[0])
    return wall, outer, shape, "ijk"[n]+("+" if high else "−")


def first_cell(grid,index):
    """One-based i, j, k of the first interior cell in a wall patch."""
    _,ranges = grid.walls[index]
    return tuple(max(0,a)+1 for a,_ in ranges)


def wall_patches(folder, g, info, stack):
    """Read the node plane on the wall and the first plane inside the fluid."""
    offsets, start = [], 4+12*len(g.cells)
    for block in g.cells:
        offsets.append(start)
        start += 24 * math.prod(n+1 for n in block)

    require(len(info["wall_names"]) == len(g.walls), "wrong number of wall names")
    f = stack.enter_context((folder/"grid.x").open("rb"))
    raw = stack.enter_context(mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ))
    for (b, ranges), name in zip(g.walls, info["wall_names"]):
        yield b,name,patch_nodes(raw, offsets[b], g.cells[b], ranges)


def surface_sample(case, records, name, centre, row):
    r = next(records, None)
    require(r and len(r) == 7 and r[0] == name, f"wall mismatch at face {row}")
    x,y,z,cp,cf,yp = map(float, r[1:])
    require(all(abs(a-t) <= 6e-9*max(1, abs(t)) for a,t in zip((x,y,z), centre)),
            f"{case} face {row} projected point differs from grid")
    require(yp >= 0, f"negative y+ at face {row}")
    require(all(map(math.isfinite,(cp,cf,yp))), f"nonfinite value at face {row}")
    return cp,cf,yp


def extract(folder, runs, mirror=False):
    folder = Path(folder)
    g = read_grid(folder)
    info = read(folder, "grid.json")
    require(info["pass"] is True and 0 < g.wall_faces < (1 << 24),
            "use a passed mesh with 1 to 16,777,215 wall faces")
    require(not (mirror and g.two_d), "mirror requires a three-dimensional half-model")
    patches, xyz, samples = [], array("f"), array("f")
    with ExitStack() as stack:
        results = [solution(Path(run), g.cells, stack) for run in runs]
        for b,name,(wall,outer,(nx,ny),side) in wall_patches(folder,g,info,stack):
            patches.append(dict(name=name, block=b+1, side=side, nx=nx, ny=ny,
                                cell=first_cell(g,len(patches)),
                                node=len(xyz)//3, start=len(samples)//4))
            for point in wall:
                xyz.extend(point)
            # Match solver/core/mesh.cpp exactly, including reversed map ranges.
            for j in range(ny):
                for i in range(nx):
                    k = i+(nx+1)*j
                    idx = (k,k+1,k+nx+1,k+nx+2)
                    area, centre = face_metrics([wall[v] for v in idx], [outer[v] for v in idx])
                    samples.extend((*centre, area))
                    row = len(samples)//4
                    for case, records, values in results:
                        values.extend(surface_sample(case["case"],records,name,centre,row))
        for meta, records, values in results:
            require(next(records, None) is None, "extra rows in surface.csv")
            meta["values"] = pack(values)
    if mirror:
        require(min(xyz[1::3]) >= -1e-8 and max(xyz[1::3]) > 0,
                "mirror expects the positive-y side of a symmetric model")
    require(len(samples) == 4*g.wall_faces, "wall count mismatch")
    return dict(grid=info["case"], level=info["level"], cells=sum(map(math.prod, g.cells)),
                blocks=len(g.cells), mirror=mirror, twoD=g.two_d, patches=patches,
                faces=g.wall_faces, xyz=pack(xyz), samples=pack(samples),
                runs=[meta for meta,_,_ in results])


def render(data, output):
    template = Path(__file__).with_name("walls.html").read_text(encoding="utf-8")
    # User-provided labels must stay inside JSON, even if they contain HTML.
    payload = json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",",":")).replace("<", r"\u003c")
    require(template.count("__WALL_DATA__") == 1, "invalid HTML template")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="utf-8") as f:
        f.write(template.replace("__WALL_DATA__", payload))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("grid", type=Path)
    p.add_argument("runs", nargs="*", type=Path)
    p.add_argument("--mirror", action="store_true", help="also display a reflection about y = 0")
    p.add_argument("--out", type=Path, required=True, help="a new .html path")
    a = p.parse_args()
    try:
        require(a.out.suffix.lower() == ".html" and not a.out.exists(), "choose a new .html file")
        data = extract(a.grid, a.runs, a.mirror)
        render(data, a.out)
        print(f"{a.out}  {data['faces']:,} faces, {len(data['patches'])} wall patches, {len(a.runs)} runs")
    except (OSError, ValueError, KeyError, TypeError, OverflowError, csv.Error) as err:
        p.error(str(err))


if __name__ == "__main__":
    main()
