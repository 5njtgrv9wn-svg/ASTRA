"""Area and face-count summaries of negative signed Cf on the upper ONERA M6 wing."""
import csv
import json
import math
from pathlib import Path
import struct

if __package__:
    from .memory import read_grid, require
else:
    from memory import read_grid, require


SPAN = 1.47601797621980  # Last wing section in sharp root chords, before the rounded cap.
# Wake cells, chordwise faces per side, spanwise wing faces (mesh/src/roundtip3d.hpp).
PATCH = {"coarse": (18, 63, 24), "medium": (24, 84, 32), "fine": (36, 126, 48)}


def _geometry(wall, outer):
    """Reproduce the face vector and the wall projection used by solver/core/mesh.cpp."""
    a, b, c, d = wall
    u = [x-y for x, y in zip(d, a)]
    v = [x-y for x, y in zip(c, b)]
    normal = [u[i-2]*v[i-1] - u[i-1]*v[i-2] for i in range(3)]
    length = math.hypot(*normal)
    require(math.isfinite(length) and length > 0, "invalid M6 wing area")
    face = [sum(axis)/4 for axis in zip(*wall)]
    cell = [sum(axis)/8 for axis in zip(*wall, *outer)]
    scale = sum((x-y)*n for x, y, n in zip(face, cell, normal)) / length**2
    return 0.5*length, tuple(x+scale*n for x, n in zip(cell, normal))


def _faces(path, grid, wake, side, span):
    # Read only two j planes of the first PLOT3D block, omitting the wake.
    ni, nj, nk = (n+1 for n in grid.cells[0])
    start = 4 + 12*len(grid.cells)
    chord = struct.Struct(f"<{2*side+1}d")
    points = {}
    with path.open("rb") as f:
        for j in range(2):
            for k in range(span+1):
                coords = []
                for axis in range(3):
                    f.seek(start + 8*(wake + ni*(j + nj*(k + nk*axis))))
                    coords.append(chord.unpack(f.read(chord.size)))
                points[j,k] = list(zip(*coords))
    require(abs(points[0,0][0][0] - points[0,0][side][0] - 1) < 1e-6 and
            abs(points[0,0][0][1]) < 1e-6 and abs(points[0,span][0][1] - SPAN) < 1e-6,
            "unexpected M6 root chord or span")
    # ASTRA exports the wing patch in i-major, k-fast order on j-min.
    for i in range(2*side):
        for k in range(span):
            wall, outer = ([points[j,t][s] for s in (i,i+1) for t in (k,k+1)] for j in (0,1))
            yield _geometry(wall, outer)


def shear_metrics(grid_path, run_path):
    """Read native grid and run directories. Return a flat numeric dict.

    The upper and outer_upper prefixes select z > 0 and, for the latter,
    y / SPAN >= 0.8 using the wall projection of the first-cell centre.
    Whole faces contribute their face-vector magnitude in squared root chords.
    A negative sign denotes reversed streamwise traction. This is a diagnostic
    of the calculated flow and does not locate a three-dimensional separation line.
    """
    folder = Path(grid_path)
    grid = read_grid(folder)
    meta = json.loads((folder/"grid.json").read_text(encoding="utf-8"))
    require(meta.get("case") == "onera_m6" and meta.get("level") in PATCH and meta.get("pass") is True,
            "expected a checked baseline M6 grid")
    wake, side, span = PATCH[meta["level"]]
    require(len(grid.cells) == 4 and grid.cells[0][0] == 2*(wake + side) and
            meta["wall_names"] == ["wing"] + ["wing_tip"]*3 and
            grid.walls[0][0] == 0 and
            list(map(tuple, grid.walls[0][1])) == [(wake, wake + 2*side), (-1, 1), (0, span)],
            "unexpected M6 wing patch")

    upper, outer = [], []
    with (Path(run_path)/"surface.csv").open(encoding="utf-8", newline="") as f:
        rows = csv.DictReader(f)
        keys = ("x", "y", "z", "cf")
        require(set(("wall_name",) + keys).issubset(rows.fieldnames or ()), "missing M6 surface columns")
        for index, (area, position) in enumerate(_faces(folder/"grid.x", grid, wake, side, span)):
            row = next(rows, None)
            require(row is not None and row.get("wall_name") == "wing", "missing M6 wing face")
            require(all(row[key] for key in keys), f"incomplete M6 wing face {index}")
            x, y, z, cf = (float(row[key]) for key in keys)
            # run.cpp exports coordinates with nine significant digits.
            require(all(abs(a-b) <= 6e-9 for a, b in zip((x,y,z), position)) and
                    (z > 0 if index < side*span else z < 0) and math.isfinite(cf),
                    f"M6 wing face {index} has invalid shear, coordinates or ordering")
            if z > 0:
                upper.append((area, cf < 0))
                if y >= 0.8*SPAN:
                    outer.append((area, cf < 0))
        tips = [r["wall_name"] for r in rows]
        require(tips == ["wing_tip"]*(grid.wall_faces - 2*side*span), "unexpected M6 surface rows")

    result = {}
    for prefix, faces in (("upper", upper), ("outer_upper", outer)):
        require(faces, f"no {prefix} wing faces")
        negative = [a for a, reverse in faces if reverse]
        area = math.fsum(a for a, _ in faces)
        reversed_area = math.fsum(negative)
        result[prefix+"_faces"] = len(faces)
        result[prefix+"_area"] = area
        result[prefix+"_negative_cf_faces"] = len(negative)
        result[prefix+"_negative_cf_area"] = reversed_area
        result[prefix+"_negative_cf_face_fraction"] = len(negative)/len(faces)
        result[prefix+"_negative_cf_area_fraction"] = reversed_area/area
    return result
