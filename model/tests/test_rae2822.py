"""The files used here hold NACA 0012 points: they test the reader, not RAE 2822."""
import math
import os
import tempfile
import unittest
from model import rae2822
from model.tests.test_spline import naca_points


def text(blunt=0.0, header=True):
    p = naca_points(65)
    lower, upper = p[64::-1], p[64:]
    rows = ["# source: NACA-derived test points", "# units: chord"]
    if header:
        rows.append("surface,x,z")
    for name, side, sign in (("upper", upper, 1), ("lower", lower, -1)):
        rows += ["%s,%r,%r" % (name, x, z + sign*0.5*blunt*x) for x, z in side]
    return "\n".join(rows) + "\n"


class Rae2822(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.addCleanup(self.dir.cleanup)

    def file(self, content):
        path = os.path.join(self.dir.name, "c.csv")
        with open(path, "w") as f:
            f.write(content)
        return path

    def test_missing_file(self):
        with self.assertRaisesRegex(FileNotFoundError, "NASA.*not in place"):
            rae2822.build(os.path.join(self.dir.name, "none.csv"))

    def test_sharp(self):
        for header in (True, False):
            g = rae2822.build(self.file(text(header=header)))
            self.assertEqual(g.info["trailing_edge"], "sharp")
            self.assertEqual(g.info["trailing_edge_thickness"], 0.0)
            self.assertEqual(g.info["points"], 129)
            self.assertIn("units: chord", g.info["file_comments"])
            s, te = g.surfaces["airfoil"], g.edges["trailing_edge_upper"]
            for t in (0.0, 1.0):
                self.assertEqual(tuple(s.point(t, 0.0)[0]), tuple(te.point(0.0)[0]))
            le = g.edges["leading_edge"].point(0.0)[0]
            self.assertLess(math.dist(le, s.point(g.info["leading_edge_t"], 0.0)[0]), 1e-15)
            self.assertAlmostEqual(g.info["max_thickness"], 0.11897, 4)

    def test_blunt_kept(self):
        g = rae2822.build(self.file(text(blunt=0.004)))
        self.assertEqual(g.info["trailing_edge"], "blunt")
        self.assertAlmostEqual(g.info["trailing_edge_thickness"], 0.004, 9)
        self.assertNotIn("trailing_edge", g.edges)
        s = g.surfaces["airfoil"]
        self.assertEqual(tuple(s.point(0.0, 1.0)[0]),
                         tuple(g.edges["trailing_edge_lower"].point(1.0)[0]))
        self.assertEqual(tuple(s.point(1.0, 1.0)[0]),
                         tuple(g.edges["trailing_edge_upper"].point(1.0)[0]))

    def test_normals_and_projection(self):
        s = rae2822.build(self.file(text())).surfaces["airfoil"]
        for t in (0.05, 0.3, 0.5, 0.7, 0.95):
            p, m = s.point(t, 0.5)[0], s.normal(t, 0.5)[0]
            self.assertGreater(m[2]*p[2] if t != 0.5 else -m[0], 0.0)
            q = [p[c] + 1e-3*m[c] for c in range(3)]
            _, _, r, d = s.project([q])
            self.assertAlmostEqual(d[0], 1e-3, 9)
            self.assertLess(math.dist(r[0], p), 1e-7)

    def test_bad_files(self):
        good = text()
        lines = good.splitlines()
        for bad in (good + "upper,abc,0\n", good + "middle,0.5,0\n", good + "upper,0.5\n",
                    good + "upper,nan,0\n", good + "upper,0.5,0.01\n",
                    "\n".join(l for l in lines if not l.startswith("lower")),
                    # percent of chord instead of chord 1
                    "\n".join("%s,%r,%r" % (a, 100*float(x), 100*float(z)) for a, x, z in
                              (l.split(",") for l in lines[3:]))):
            with self.assertRaises(ValueError):
                rae2822.build(self.file(bad))


if __name__ == "__main__":
    unittest.main()
