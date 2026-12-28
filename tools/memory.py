#!/usr/bin/env python3
"""Estimate ASTRA CPU and production Metal array sizes from a native grid.

Pass a grid directory or a standalone NMF file. No solver, mesh coordinates,
Metal device or third-party libraries are required. See docs/memory.md.
"""
import argparse
from collections import Counter
from dataclasses import dataclass, field
import json
from math import prod
from pathlib import Path
import re
import struct
import sys

GIB = 1 << 30
PAGE = 16384  # Apple silicon. Arr<T> uses separate, page-aligned mappings.
TYPES = {"WALL", "FARFIELD", "SYMMETRY-Y", "INFLOW_TOTAL", "OUTFLOW_PRESSURE", "SLIP_WALL"}
NORMAL = (2, 2, 0, 0, 1, 1)  # k-, k+, i-, i+, j-, j+


def require(valid, message):
    if not valid:
        raise ValueError(message)


def records(stream):
    separators = str.maketrans({ch: " " for ch in "'\","})
    for number, line in enumerate(stream, 1):
        words = re.split(r"[#!]", line, maxsplit=1)[0].translate(separators).split()
        if words:
            yield f"{stream.name} line {number}", words


def numbers(words, count, at):
    require(len(words) == count, f"{at} expected {count} integer columns")
    for w in words:
        require(re.fullmatch(r"[+-]?[0-9]+", w) and abs(int(w)) <= 10**9,
                f"{at} invalid integer {w!r}")
    return tuple(map(int, words))


def corners(coverage, p, q, sign):
    # A rectangle's 2-D finite difference has four nonzero entries. Summing
    # those entries tests exact coverage even when overlap and gap areas cancel.
    for x, dx in zip(p, (1, -1)):
        for y, dy in zip(q, (1, -1)):
            coverage[x, y] += dx * dy * sign


@dataclass
class Grid:
    cells: list  # one (ni, nj, nk) per block
    two_d: bool
    padded: int
    joins: int = 0
    copies: int = 0
    faces: int = 0
    wall_faces: int = 0
    walls: list = field(default_factory=list)
    checked: list = field(default_factory=list)


def read_map(stream):
    lines = records(stream)
    at, words = next(lines, (stream.name, []))
    count, = numbers(words, 1, at)
    require(1 <= count <= 100000, f"{at} expected 1 to 100000 blocks")
    cells = []
    total = 0
    for block in range(1, count + 1):
        at, words = next(lines, (f"{stream.name} missing block {block}", []))
        index, *nodes = numbers(words, 4, at)
        require(index == block, f"{at} expected block {block} in sequence")
        require(min(nodes) >= 2 and max(nodes) <= 100000 and prod(nodes) <= 100000000,
                f"{at} invalid or oversized block dimensions")
        cells.append(tuple(n - 1 for n in nodes))
        total += prod(n + 3 for n in nodes)
        require(total <= 2000000000, f"{at} grid exceeds ASTRA's padded index limit")
    thin = [k == 1 for i, j, k in cells]
    require(all(thin) or not any(thin), f"{stream.name} mixed 2D and 3D blocks")
    grid = Grid(cells, all(thin), total)
    seen = {}

    def side(fields, kind, at):
        b, f, s1, e1, s2, e2 = numbers(fields, 6, at)
        require(1 <= b <= count and 1 <= f <= 6, f"{at} invalid block {b} or face {f}")
        dims = cells[b - 1]
        n = NORMAL[f - 1]
        p, q = (n + 1) % 3, (n + 2) % 3
        a, z = sorted((s1 - 1, e1 - 1)), sorted((s2 - 1, e2 - 1))
        require(0 <= a[0] < a[1] <= dims[p] and 0 <= z[0] < z[1] <= dims[q],
                f"{at} empty or out-of-range patch on block {b} face {f}")
        lengths = (a[1] - a[0], z[1] - z[0])
        corners(seen.setdefault((b, f), Counter()), a, z, 1)
        if grid.two_d and n == 2:
            require(kind == "SYMMETRY-Y", f"{at} thin k sides require Symmetry-Y")
        else:
            require(dims[n] >= 2, f"{at} block {b} needs two cells normal to face {f}")
            if kind != "ONE_TO_ONE":
                grid.faces += prod(lengths)
            if kind == "WALL":
                # Half-open cell ranges covering the interior row and its first ghost.
                r = [None] * 3
                r[p], r[q] = a, z
                r[n] = (-1, 1) if f % 2 else (dims[n] - 1, dims[n] + 1)
                grid.walls.append((b - 1, r))
                grid.wall_faces += prod(lengths)
        return lengths

    for at, words in lines:
        kind = words[0].upper()
        if kind == "ONE_TO_ONE":
            require(len(words) == 14 and words[-1].upper() in ("TRUE", "FALSE"),
                    f"{at} ONE_TO_ONE needs 12 integers and TRUE or FALSE")
            left = side(words[1:7], kind, at)
            right = side(words[7:13], kind, at)
            if words[-1].upper() == "TRUE":
                right = right[::-1]
            require(left == right, f"{at} join sizes differ after applying Swap")
            grid.joins += 1
            grid.copies += 4 * prod(left)
        else:
            require(kind in TYPES, f"{at} unknown ASTRA boundary {words[0]!r}")
            side(words[1:], kind, at)

    for b, dims in enumerate(cells, 1):
        for f, n in enumerate(NORMAL, 1):
            coverage = seen.pop((b, f), Counter())
            corners(coverage, (0, dims[(n + 1) % 3]), (0, dims[(n + 2) % 3]), -1)
            require(not any(coverage.values()),
                    f"{stream.name} gap or overlap on block {b} face {f}")
    grid.checked.append("map")
    return grid


def read_grid(path):
    path = Path(path)
    nmf = path / "grid.nmf" if path.is_dir() else path
    with nmf.open(encoding="utf-8") as stream:
        g = read_map(stream)
    # A standalone NMF is enough. Check matching companions if supplied.
    plot, metadata = nmf.with_suffix(".x"), nmf.with_suffix(".json")
    points = [[n + 1 for n in block] for block in g.cells]
    if plot.exists():
        with plot.open("rb") as stream:
            require(stream.read(4) == struct.pack("<i", len(points)),
                    f"{plot} missing or inconsistent block count")
            for b, nodes in enumerate(points, 1):
                require(stream.read(12) == struct.pack("<3i", *nodes),
                        f"{plot} missing or inconsistent block {b} dimensions")
            require(plot.stat().st_size == stream.tell() + 24 * sum(map(prod, points)),
                    f"{plot} incorrect PLOT3D file size")
        g.checked.append("PLOT3D header and length")
    if metadata.exists():
        try:
            meta = json.loads(metadata.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise ValueError(f"{metadata} {exc}") from exc
        require(isinstance(meta, dict), f"{metadata} expected a JSON object")
        counts = list(map(prod, g.cells))
        for key in ("cells_total", "total_cells"):
            require(key not in meta or meta[key] == sum(counts), f"{metadata} inconsistent {key}")
        require(meta.get("two_d", g.two_d) is g.two_d, f"{metadata} inconsistent two_d")
        require(meta.get("block_points", points) == points, f"{metadata} inconsistent block_points")
        require(meta.get("cells_per_block", counts) in (counts, list(map(list, g.cells))),
                f"{metadata} inconsistent cells_per_block")
        names = meta.get("wall_names")
        require(isinstance(names, list) and len(names) == len(g.walls) and
                all(isinstance(v, str) and not set(v).intersection(',"\n') for v in names),
                f"{metadata} wall_names must contain one valid name per WALL row")
        g.checked.append("JSON metadata")
    return g


def wall_pages(g):
    """Count distinct mapping pages written by GpuSolver::download_walls()."""
    if not g.walls:
        return 0
    starts, offset = [], 0
    for block in g.cells:
        starts.append(offset)
        offset += prod(n + 4 for n in block)
    total = 0
    # Element size and first/last bytes written by copy_cell in grad, tp, src.
    for width, first, last in ((72, 0, 71), (32, 8, 19), (16, 8, 15)):
        marked = bytearray((g.padded * width + PAGE - 1) // PAGE)
        for b, ranges in g.walls:
            i, j, _ = g.cells[b]
            strides = (1, i + 4, (i + 4) * (j + 4))
            base = starts[b] + sum((lo + 2) * h for (lo, hi), h in zip(ranges, strides))
            # Merge rows or planes when adjacent writes cannot skip a page.
            span = 0
            steps = []
            for (lo, hi), h in zip(ranges, strides):
                if (h - span) * width <= PAGE:
                    span += (hi - lo - 1) * h
                    steps.append((0,))
                else:
                    steps.append(range(0, (hi - lo) * h, h))
            for k in steps[2]:
                for j in steps[1]:
                    index = base + k + j
                    lo = (index * width + first) // PAGE
                    hi = ((index + span) * width + last) // PAGE + 1
                    marked[lo:hi] = bytes([1]) * (hi - lo)
        total += marked.count(1)
    return total


def capacity(n):
    """Apple libc++ capacity after pushing n elements into an empty vector."""
    return 1 << (n - 1).bit_length() if n else 0


def estimate(path):
    g = read_grid(path)
    cells = sum(map(prod, g.cells))
    n, b, joins, faces = g.padded, len(g.cells), g.copies, g.faces
    points = sum(prod(m + 1 for m in dims) for dims in g.cells)
    rows = sum(j * k for i, j, k in g.cells)
    lines = sum(i * k for i, j, k in g.cells)
    y, z = sum(j for i, j, k in g.cells), sum(k for i, j, k in g.cells)
    dims = 2 if g.two_d else 3
    counts = dict(blocks=b, dimensions=dims, physical_cells=cells, padded_cells=n,
                  mesh_points=points, joins=g.joins, ghost_copies=joins, boundary_faces=faces,
                  wall_faces=g.wall_faces, lines=lines, rows=rows)

    # Exactly the make() calls in solver/metal/gpu.mm, excluding same() aliases.
    buffers = dict(geometry=104*n, state=28*n, saved_state=28*n, diagonal=100*n,
                   residual=28*n, turbulence=20*n, mass_flux=12*n, time_step=4*n,
                   upper=100*n, lower=100*n, update=20*n, line_work=20*n, scalar=8*n,
                   boundary_type=n, destination=4*joins, source=4*joins, faces=28*faces,
                   outside=28*faces, line=8*lines, partial=8*(lines//64+1), control=20,
                   indirect=4*(6*b+9), full=4*(6*b+9), counters=8, norms=20*rows)
    buffers = {key: max(16, amount) for key, amount in buffers.items()}
    metal = sum(buffers.values())

    cap = capacity
    index_bytes = 12 * (2*cap(rows) + cap(rows+y) + cap(rows+z) + cap(lines))
    host = dict(boundary_types=n, ghost_lists=8*cap(joins), face_records=84*cap(faces),
                outside_states=28*faces, row_and_line_indices=index_bytes)
    fixed = sum(host.values())
    mesh, metrics, initial = 24*points, 208*n, 132*n
    wall, output = PAGE*wall_pages(g), 4*cells
    original = fixed + metal + mesh
    staged = fixed + metal

    def cpu(s):
        # 96 state/geometry/work reals, two matrices per flux direction,
        # two line factors with two extra ints. Outside states use s bytes.
        return mesh + fixed + metrics + (s*(96 + 50*dims + 50) + 8)*n + 7*(s-4)*faces

    stages = dict(metal_buffers=metal, host_setup=fixed+mesh+metrics+initial,
                  original_transfer=original+initial, staged_transfer=staged,
                  original_iteration=original+wall, staged_iteration=staged+wall,
                  original_output=original+wall+output, staged_output=staged+wall+output,
                  cpu_single_capacity=cpu(4), cpu_double_capacity=cpu(8))
    return dict(counts=counts, cells_ijk=g.cells, checked=g.checked,
                padding_percent=100*(n-cells)/cells, page_bytes=PAGE,
                metal_buffer_bytes=buffers, host_metadata_bytes=host,
                wall_page_bytes=wall, largest_metal_buffer_bytes=max(buffers.values()),
                transfer_savings_bytes=mesh+initial, stage_bytes=stages,
                gib={k: v/GIB for k, v in stages.items()},
                gib_per_million_cells={k: v/GIB*1e6/cells for k, v in stages.items()})


def report(result):
    c = result["counts"]
    print(f"ASTRA {c['dimensions']}D   {c['blocks']} blocks   {c['physical_cells']:,} physical cells"
          f"   {c['padded_cells']:,} padded (+{result['padding_percent']:.2f}%)")
    print(f"{c['mesh_points']:,} points   {c['joins']} joins   {c['ghost_copies']:,} ghost copies"
          f"   {c['boundary_faces']:,} boundary faces   {c['wall_faces']:,} wall faces")
    print("Checked " + ", ".join(result["checked"]))
    print(f"\n{'Array allocation':<30} {'Bytes':>18} {'GiB':>11} {'GiB / million':>16}")
    for name, amount in result["stage_bytes"].items():
        label = name.replace("_", " ").replace("cpu", "CPU").replace("metal", "Metal")
        print(f"{label:<30} {amount:>18,} {result['gib'][name]:>11.5f}"
              f" {result['gib_per_million_cells'][name]:>16.5f}")
    print(f"\nLargest Metal buffer {result['largest_metal_buffer_bytes']:,} bytes"
          f"   Staged transfer saves {result['transfer_savings_bytes']:,} bytes")
    print("Each row stands alone. Rates use physical cells. Metal uses single precision.")
    print("Allow extra space for runtime, output text, restart and macOS. See docs/memory.md.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    paths = parser.add_mutually_exclusive_group(required=True)
    paths.add_argument("path", type=Path, nargs="?", help="grid directory or NMF file")
    paths.add_argument("--grid", type=Path, help="grid directory or NMF file")
    parser.add_argument("--json", action="store_true", help="include individual allocations in bytes")
    args = parser.parse_args()
    try:
        result = estimate(args.grid or args.path)
    except (ValueError, OSError, RecursionError) as exc:
        sys.exit(f"memory: {exc}")
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        report(result)


if __name__ == "__main__":
    main()
