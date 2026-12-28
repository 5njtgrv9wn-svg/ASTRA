"""Offline checks of M6 shear weighting with synthetic PLOT3D and surface files."""
import json
import math
from pathlib import Path
import struct
import tempfile
import unittest

if __package__:
    from .m6_shear import SPAN, shear_metrics
else:
    from m6_shear import SPAN, shear_metrics


def fixture(folder, wake=18, side=63, span=24, level="coarse"):
    """Diamond section, constant chord, uneven span rows, three dummy cap blocks."""
    ni = 2*(wake+side)
    dims = [(ni, 2, span)] + [(2, 2, 2)]*3
    nodes = [[n+1 for n in block] for block in dims]
    meta = dict(case="onera_m6", level=level, **{"pass": True}, block_points=nodes,
                wall_names=["wing"] + ["wing_tip"]*3, cells_total=sum(map(math.prod, dims)))
    (folder/"grid.json").write_text(json.dumps(meta), encoding="utf-8")
    with (folder/"grid.nmf").open("w", encoding="utf-8") as f:
        print(4, file=f)
        for b, block in enumerate(nodes, 1):
            print(b, *block, file=f)
        for b, (nx, ny, nz) in enumerate(nodes, 1):
            for face, (u, v) in enumerate(((nx,ny), (nx,ny), (ny,nz), (ny,nz), (nz,nx), (nz,nx)), 1):
                if face == 5 and b == 1:
                    print("WALL", b, face, 1, u, wake+1, v-wake, file=f)
                    print("FARFIELD", b, face, 1, u, 1, wake+1, file=f)
                    print("FARFIELD", b, face, 1, u, v-wake, v, file=f)
                else:
                    print("WALL" if face == 5 else "FARFIELD", b, face, 1, u, 1, v, file=f)

    first_outer = 3*span//4
    ys = [SPAN*.8*k/first_outer for k in range(first_outer+1)]
    ys.extend(SPAN*(.9+.1*k/(span-first_outer-1)) for k in range(span-first_outer))
    def profile(i):
        x = abs(i-side)/side
        z = .1*min(x/2, 1-x)
        return x, z if i < side else -z

    with (folder/"grid.x").open("wb") as f:
        f.write(struct.pack("<i", 4))
        for block in nodes:
            f.write(struct.pack("<3i", *block))
        for axis in range(3):
            for y in ys:
                for j in range(3):
                    points = [profile(i-wake) for i in range(ni+1)]
                    row = [(x, y+j*2e-6, z+j*2e-6)[axis] for x,z in points]
                    f.write(struct.pack(f"<{ni+1}d", *row))
        f.write(bytes(24*sum(map(math.prod, nodes[1:]))))

    with (folder/"surface.csv").open("w", encoding="utf-8") as f:
        print("wall_name,x,y,z,cp,cf,yplus", file=f)
        for i in range(2*side):
            x0, z0 = profile(i)
            x1, z1 = profile(i+1)
            # The inclined wall projects the off-wall z offset onto its tangent.
            m = (z1-z0)/(x1-x0)
            dx = 1e-6*m/(1+m*m)
            x, z = (x0+x1)/2 + dx, (z0+z1)/2 + m*dx
            for k in range(span):
                y = (ys[k]+ys[k+1])/2 + 1e-6
                cf = -1 if i >= side or k == first_outer else 0
                print(f"wing,{x:.9g},{y:.9g},{z:.9g},0,{cf},1", file=f)
        for _ in range(12):
            print("wing_tip,0,0,0,0,-1,1", file=f)


class ShearMetrics(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def test_uneven_rows_and_exclusions(self):
        length = math.hypot(2/3, 1/30) + math.hypot(1/3, 1/30)
        for args in [(18,63,24,"coarse"), (24,84,32,"medium"), (36,126,48,"fine")]:
            with self.subTest(level=args[3]):
                fixture(self.folder, *args)
                result = shear_metrics(self.folder, self.folder)
                self.assertEqual(len(result), 12)
                _, side, span, _ = args
                for prefix, n, width in (("upper", span, 1), ("outer_upper", span//4, .2)):
                    self.assertEqual(result[prefix+"_faces"], side*n)
                    self.assertEqual(result[prefix+"_negative_cf_faces"], side)
                    self.assertAlmostEqual(result[prefix+"_area"], width*length*SPAN)
                    self.assertAlmostEqual(result[prefix+"_negative_cf_area"], .1*length*SPAN)
                    self.assertAlmostEqual(result[prefix+"_negative_cf_face_fraction"], 1/n)
                    self.assertAlmostEqual(result[prefix+"_negative_cf_area_fraction"], .1/width)

    def test_reject_inconsistent_surface(self):
        fixture(self.folder)
        path = self.folder/"surface.csv"
        lines = path.read_text(encoding="utf-8").splitlines()
        for change in ("swapped", "missing", "extra", "nonfinite", "incomplete", "lower"):
            with self.subTest(change=change):
                rows = lines.copy()
                if change == "swapped":
                    rows[1], rows[2] = rows[2], rows[1]
                elif change == "missing":
                    del rows[1]
                elif change == "extra":
                    rows.append(rows[1])
                elif change == "nonfinite":
                    rows[1] = rows[1].replace(",0,0,1", ",0,nan,1")
                elif change == "incomplete":
                    rows[1] = "wing,1,1,1"
                else:
                    rows[1513] = rows[1]
                path.write_text("\n".join(rows)+"\n", encoding="utf-8")
                with self.assertRaises(ValueError):
                    shear_metrics(self.folder, self.folder)

    def test_reject_wrong_grid(self):
        fixture(self.folder)
        path = self.folder/"grid.json"
        meta = json.loads(path.read_text(encoding="utf-8"))
        for bad in ({"case": "onera_m6_shock"}, {"pass": False}, {"level": "medium"}):
            with self.subTest(bad=bad):
                path.write_text(json.dumps({**meta, **bad}), encoding="utf-8")
                with self.assertRaises(ValueError):
                    shear_metrics(self.folder, self.folder)


if __name__ == "__main__":
    unittest.main()
