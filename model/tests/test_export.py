"""The C++ reader must reproduce the Python shape."""
import math
import os
import subprocess
import tempfile
import unittest
from model import naca0012, rae2822, onera_m6
from model.api import load
from model.export import export, nurbs_surface
from model.nurbs import NurbsSurface

HERE = os.path.dirname(os.path.abspath(__file__))


class Export(unittest.TestCase):
    def test_naca0012_cpp_matches_formula(self):
        self.compare(export("naca0012"), naca0012.section, load("naca0012").surfaces["airfoil"])

    def test_spline_section_cpp_matches_python(self):
        """The RAE 2822 path, on made-up blunt points derived from NACA 0012."""
        xs = [(1 - math.cos(math.pi*i/64))/2 for i in range(65)]
        with tempfile.TemporaryDirectory() as d:
            src, out = os.path.join(d, "c.csv"), os.path.join(d, "x.bsp")
            with open(src, "w") as f:
                for side, sign in (("upper", 1), ("lower", -1)):
                    for x in xs:
                        f.write("%s,%.17g,%.17g\n"
                                % (side, x, sign*(naca0012.thickness(x) + 0.001*x)))
            g = rae2822.build(src)
            self.assertEqual(g.info["trailing_edge"], "blunt")
            with open(out, "w") as f:
                f.write("\n".join(rae2822.bspline_text(src)))
            self.compare(out, g.spline.section, g.surfaces["airfoil"], closed=False)

    def test_rational_surface_cpp_matches_python(self):
        """A quarter cylinder with a bend along it; both normal directions."""
        r = math.sqrt(0.5)
        arc = [(1., 0., 1.), (1., 1., r), (0., 1., 1.)]
        rows = [[(x, y, z + b) for y, b in ((0., 0.), (1., 0.2), (2., 0.1), (3., 0.4))]
                for x, z, _ in arc]
        weights = [[w]*4 for _, _, w in arc]
        for flip in (False, True):
            s = NurbsSurface(2, 2, [0, 0, 0, 1, 1, 1], [0, 0, 0, 0.4, 1, 1, 1], rows, weights,
                             flip=flip)
            with tempfile.TemporaryDirectory() as d:
                exe, out = os.path.join(d, "dump"), os.path.join(d, "x.bsp")
                with open(out, "w") as f:
                    f.write("\n".join(["bsp 1 test"] + nurbs_surface("wing", s) + ["end"]))
                subprocess.run(["clang++", "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-o",
                                exe, os.path.join(HERE, "shape_dump3d.cpp")], check=True)
                text = subprocess.run([exe, out], check=True, capture_output=True, text=True).stdout
            self.assertEqual(len(text.splitlines()), 441)
            for line in text.splitlines():
                a = [float(c) for c in line.split()]
                want = list(s.point(a[0], a[1])[0]) + list(s.normal(a[0], a[1])[0]) + [1e-3, 1e-3]
                self.assertLess(max(abs(p - q) for p, q in zip(a[2:], want)), 1e-12)

    @unittest.skipUnless(os.path.isfile(onera_m6.PATH), "run python3 tools/fetch_data.py m6 for ONERA CAD tests")
    def test_m6_cpp_matches_python(self):
        self.check_3d("onera_m6", 1e-14)

    def test_projection_finds_points_without_a_guess(self):
        """Includes the CRM when its exported file is there."""
        files = [os.path.join(HERE, "..", "shapes", "onera_m6.bsp")]
        crm = os.path.join(HERE, "..", "shapes", "crm_wbt.bsp")
        files += [crm] if os.path.isfile(crm) else []
        with tempfile.TemporaryDirectory() as d:
            exe = os.path.join(d, "find")
            subprocess.run(["clang++", "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-o", exe,
                            os.path.join(HERE, "shape_find.cpp")], check=True)
            out = subprocess.run([exe] + files, check=True, capture_output=True, text=True)
        self.assertEqual(out.stdout.split()[0], "0", out.stderr[:2000])

    def check_3d(self, name, edge_limit):
        path, g = export(name), load(name)
        with tempfile.TemporaryDirectory() as d:
            exe = os.path.join(d, "check")
            subprocess.run(["clang++", "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-o", exe,
                            os.path.join(HERE, "shape_check.cpp")], check=True)
            lines = subprocess.run([exe, path], check=True, capture_output=True,
                                   text=True).stdout.splitlines()
        self.assertLess(float(lines[0].split()[1]), edge_limit)
        self.assertEqual(len(lines), 1 + 169*len(g.surfaces))
        for line in lines[1:]:
            w = line.split()
            u, v, *got = map(float, w[1:])
            s = g.surfaces[w[0]]
            self.assertLess(math.dist(got[:3], s._point(u, v)), 1e-12, line)
            self.assertLess(math.dist(got[3:], s._normal(u, v)),
                            1e-4 if u in (0.0, 1.0) and w[0] == "wing_tip" else 1e-8, line)

    def compare(self, path, section, s, closed=True):
        with tempfile.TemporaryDirectory() as d:
            exe = os.path.join(d, "dump")
            subprocess.run(["clang++", "-std=c++20", "-O2", "-Wall", "-Wextra", "-Werror", "-o", exe,
                            os.path.join(HERE, "shape_dump.cpp")], check=True)
            text = subprocess.run([exe, path], check=True, capture_output=True, text=True).stdout
        rows = [[float(a) for a in r.split()] for r in text.splitlines()]
        self.assertEqual(len(rows), 1001)
        point = normal = proj = 0.0
        for r in rows:
            x, z = section(r[0])
            n = s.normal(r[0], 0.3)[0]
            point = max(point, abs(r[1]-x), abs(r[2]-0.3), abs(r[3]-z), abs(r[8]-x), abs(r[9]-z))
            normal = max([normal] + [abs(r[4+c]-n[c]) for c in range(3)])
            proj = max(proj, abs(r[7]-1e-3))
        if closed:
            self.assertEqual(rows[0][1:4], rows[-1][1:4])       # closed exactly
        self.assertLess(point, 1e-14)
        self.assertLess(normal, 1e-10)
        self.assertLess(proj, 1e-12)


if __name__ == "__main__":
    unittest.main()
