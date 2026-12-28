#!/usr/bin/env python3
"""Offline ASTRA memory estimator tests. Run with python3 tools/test_memory.py."""
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

if __package__:
    from . import memory
else:
    import memory


PLATE = """! 136 x 96 x 1
1
1, 137, 97, 2
'SLIP_WALL' 1 5 1 2 1 25
WALL 1 5 1 2 25 137
inflow_total 1 3 1 97 1 2
OUTFLOW_PRESSURE 1 4 1 97 1 2
FARFIELD 1 6 1 2 1 137
Symmetry-Y 1 1 1 137 1 97
"Symmetry-Y" 1 2 1 137 1 97 # omit thin sides from the physical list
"""

SWAP = """2
1 4 5 6
2 6 5 3
ONE_TO_ONE 1 4 1 5 1 6 2 1 6 1 1 5 true
WALL 1 1 1 4 1 5
FARFIELD 1 2 1 4 1 5
FARFIELD 1 3 1 5 1 6
FARFIELD 1 5 1 6 1 4
FARFIELD 1 6 1 6 1 4
WALL 2 2 1 6 1 5
FARFIELD 2 3 1 5 1 3
FARFIELD 2 4 1 5 1 3
FARFIELD 2 5 1 3 1 6
FARFIELD 2 6 1 3 1 6
"""


class MemoryTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.nmf = self.folder / "grid.nmf"

    def estimate(self, text):
        self.nmf.write_text(text, encoding="utf-8")
        return memory.estimate(self.folder)

    def test_measured_plate(self):
        r = self.estimate(PLATE)
        c = r["counts"]
        self.assertEqual(c["dimensions"], 2)
        self.assertEqual((c["physical_cells"], c["padded_cells"]), (13056, 70000))
        self.assertEqual((c["boundary_faces"], c["wall_faces"]), (464, 112))
        self.assertEqual(r["metal_buffer_bytes"]["source"], 16)
        s = r["stage_bytes"]
        self.assertEqual(s["metal_buffers"], 40139204)  # GpuSolver::bytes()
        self.assertEqual(s["original_transfer"], 50153828)
        self.assertEqual(s["staged_transfer"], 40275956)
        self.assertEqual(s["staged_output"] - s["staged_iteration"], 4 * 13056)
        self.assertEqual(s["cpu_single_capacity"], 84774624)
        self.assertEqual(s["cpu_double_capacity"], 153667616)
        self.assertAlmostEqual(r["gib_per_million_cells"]["metal_buffers"], 2.863247, places=6)

    def test_rotated_join(self):
        r = self.estimate(SWAP)
        c = r["counts"]
        self.assertEqual((c["physical_cells"], c["padded_cells"]), (100, 7*8*9 + 9*8*6))
        self.assertEqual((c["ghost_copies"], c["boundary_faces"]), (80, 130))
        self.assertEqual(c["wall_faces"], 32)
        self.assertEqual(r["metal_buffer_bytes"]["source"], 320)
        # Explicit cell storage for 3D includes all six directional Jacobians.
        self.assertEqual(r["stage_bytes"]["cpu_double_capacity"] - r["stage_bytes"]["cpu_single_capacity"],
                         4*296*c["padded_cells"] + 28*c["boundary_faces"])

    def test_self_join(self):
        text = PLATE.replace("'SLIP_WALL' 1 5 1 2 1 25", "ONE_TO_ONE 1 5 1 2 1 13 1 5 1 2 25 13 FALSE")
        self.assertEqual(self.estimate(text)["counts"]["ghost_copies"], 48)

    def test_bad_layout(self):
        for text, error in [
            ("", "integer columns"), ("0", "blocks"), ("2\n1 4 4 4", "missing block"),
            ("1\n2 3 4 5", "sequence"), ("1\n1 100001 2 3", "dimensions"),
            ("1\n1 1000 1000 1000", "oversized"), ("2\n1 3 4 2\n2 3 4 5", "mixed"),
            (PLATE.replace("1, 137", "1, 1_37"), "invalid integer"),
            (PLATE.replace("FARFIELD", "UNKNOWN"), "unknown"),
            (PLATE.replace("1 3 1 97", "1 3 1 98"), "out-of-range"),
            (PLATE.replace("1 3 1 97", "1 3 1 1"), "empty"),
            (PLATE.replace("1 3 1 97", "2 3 1 97"), "invalid block"),
            (PLATE.replace("1 3 1 97", "1 7 1 97"), "face 7"),
            (PLATE.replace("Symmetry-Y", "WALL"), "thin k"),
            (PLATE.replace("WALL 1 5 1 2 25 137", "WALL 1 5 1 2 26 137"), "gap"),
            # Same total face area as a valid map, with both a hole and a duplicate.
            (PLATE.replace("WALL 1 5 1 2 25 137", "WALL 1 5 1 2 24 136"), "overlap"),
            (SWAP.replace("true", "FALSE"), "join sizes"),
            (SWAP.replace("true", "perhaps"), "TRUE or FALSE"),
            (SWAP.replace("1 4 5 6", "1 2 5 6"), "two cells normal"),
        ]:
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                self.estimate(text)

    def test_companions(self):
        plot = self.folder / "grid.x"
        meta = self.folder / "grid.json"
        header = struct.pack("<4i", 1, 137, 97, 2)
        plot.write_bytes(header)
        with self.assertRaisesRegex(ValueError, "size"):
            self.estimate(PLATE)
        plot.write_bytes(struct.pack("<4i", 1, 138, 97, 2))
        with self.assertRaisesRegex(ValueError, "dimensions"):
            self.estimate(PLATE)
        with plot.open("wb") as f:
            f.write(header)
            f.truncate(len(header) + 24*137*97*2)
        for layout in ([13056], [[136, 96, 1]]):
            meta.write_text(json.dumps(dict(wall_names=["plate"], cells_per_block=layout)))
            self.assertEqual(len(self.estimate(PLATE)["checked"]), 3)
        for prop in [dict(two_d=False), dict(cells_total=1), dict(block_points=[]),
                     dict(cells_per_block=[]), dict(wall_names=[])]:
            meta.write_text(json.dumps({"wall_names": ["plate"], **prop}))
            with self.assertRaisesRegex(ValueError, next(iter(prop))):
                self.estimate(PLATE)

    def test_wall_pages(self):
        # Independent point-by-point enumeration on a box with adjacent walls.
        nx, ny, nz = 600, 3, 16
        text = "1\n1 601 4 17\n" + "".join(
            f"WALL 1 {face} 1 {u+1} 1 {v+1}\n"
            for face, (u, v) in enumerate([(nx, ny)]*2 + [(ny, nz)]*2 + [(nz, nx)]*2, 1))
        r = self.estimate(text)
        pages = set()
        for k in range(-1, nz+1):
            for j in range(-1, ny+1):
                for i in range(-1, nx+1):
                    pairs = ((i, nx), (j, ny), (k, nz))
                    if sum(0 <= x < n for x, n in pairs) < 2 or all(0 < x < n-1 for x, n in pairs):
                        continue
                    cell = i + 2 + (nx+4)*(j+2 + (ny+4)*(k+2))
                    for width, first, last in ((72, 0, 71), (32, 8, 19), (16, 8, 15)):
                        for offset in (first, last):
                            pages.add((width, (width*cell + offset)//16384))
        self.assertEqual(r["wall_page_bytes"], len(pages)*16384)

    def test_cli(self):
        command = [sys.executable, str(Path(memory.__file__).resolve())]
        self.nmf.write_text(PLATE)
        p = subprocess.run(command + ["--json", "--grid", str(self.nmf)], capture_output=True, text=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(json.loads(p.stdout)["stage_bytes"]["metal_buffers"], 40139204)
        self.nmf.write_text("bad")
        p = subprocess.run(command + [str(self.folder)], capture_output=True, text=True)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("line 1", p.stderr)
        self.assertNotIn("Traceback", p.stderr)


if __name__ == "__main__":
    unittest.main()
