"""The IGES files here are written by this test from the same memory of the format as
the reader, so passing does not prove that a real NASA file reads correctly."""
import contextlib
import io
import math
import os
import tempfile
import unittest

from model import geometry as g
from model import iges
from model.iges import IgesError, loads

R = math.sqrt(0.5)


def h(s):
    return "%dH%s" % (len(s), s)


def real(x):
    return repr(float(x)).replace("e", "D") if "e" in repr(float(x)) else "%rD0" % x


class Writer:
    def __init__(self, delim=",", end=";", units=(1, "IN"), lead=None):
        self.delim, self.end, self.d, self.p = delim, end, [], []
        first = lead if lead is not None else [h(delim), h(end)]
        self.fields = first + [
            h("test"), h("a,b;c.igs"), h("model tests"), h("1"), "32", "38", "6", "308",
            "15", h("test"), "1.0", str(units[0]), h(units[1]), "1", "0.01",
            h("20261222.120000"), "1.0E-7", "100.", h("me"), h("us"), "11", "0",
            h("20261222.120000"), ""]

    def add(self, etype, params, form=0, transform=0, colour=0, status="00000000",
            label=""):
        de, start = len(self.d) + 1, len(self.p) + 1
        tokens = [str(etype)] + [p if isinstance(p, str) else
                                 str(p) if isinstance(p, int) else real(p)
                                 for p in params]
        text, row = [], ""
        for i, t in enumerate(tokens):
            t += self.end if i == len(tokens) - 1 else self.delim
            if len(row) + len(t) > 64:
                text.append(row)
                row = ""
            row += t
        text.append(row)
        for t in text:
            self.p.append("%-64s %7dP%7d" % (t, de, len(self.p) + 1))
        a = "%8d%8d%8d%8d%8d%8d%8d%8d%8s" % (etype, start, 0, 1, 0, 0, transform, 0,
                                             status)
        b = "%8d%8d%8d%8d%8d%8s%8s%8s%8d" % (etype, 0, colour, len(text), form, "", "",
                                             label, 0)
        for x in (a, b):
            self.d.append("%sD%7d" % (x, len(self.d) + 1))
        return de

    def text(self):
        data = self.delim.join(self.fields) + self.end
        gl = ["%-72sG%7d" % (data[i:i + 72], i // 72 + 1)
              for i in range(0, len(data), 72)]
        s = ["%-72sS%7d" % ("made by test_iges.py", 1)]
        t = "S%7dG%7dD%7dP%7d" % (len(s), len(gl), len(self.d), len(self.p))
        return "\n".join(s + gl + self.d + self.p + ["%-72sT%7d" % (t, 1)]) + "\n"

    def load(self):
        return loads(self.text())


def cylinder(length=2.0, u=(0.0, 1.0), v=(0.0, 1.0)):
    """Parameters of a 128: quarter cylinder of radius 1. u index runs fastest."""
    w = [1.0, R, 1.0] * 2
    pts = [(x, y, z) for z in (0.0, length) for x, y in ((1., 0.), (1., 1.), (0., 1.))]
    a, b = u
    c, d = v
    return ([2, 1, 2, 1, 0, 0, 0, 0, 0] + [a]*3 + [b]*3 + [c]*2 + [d]*2 + w
            + [x for p in pts for x in p] + [a, b, c, d])


def polyline(pts):
    n = len(pts)
    knots = [0.0] + [float(i) for i in range(n)] + [float(n - 1)]
    return ([n - 1, 1, 0, 1, 1, 0] + knots + [1.0] * n
            + [float(c) for p in pts for c in p] + [0.0, float(n - 1), 0., 0., 1.])


BY_HAND = """\
Typed by hand, not by the writer                                        S      1
1H,,1H;,4Htest,5Ha.igs,2Hme,1H1,32,38,6,308,15,4Htest,1.0,2,2HMM,1,0.01,G      1
15H20261222.120000,1.0E-6,10.0,2Hme,2Hus,11,0,15H20261222.120000;       G      2
     110       1       0       1       0       0       0       000000000D      1
     110       0       2       1       0                    EDGE       0D      2
     126       2       0       1       0       0       0       000000000D      3
     126       0       0       2       0                               0D      4
110,1.0,2.0,3.0,4.0D0,-5.E-1,6.0;                                      1P      1
126,2,2,1,0,0,0,0.,0.,0.,1.,1.,1.,1.,0.70710678118654752,1.,           3P      2
1.,0.,0.,1.,1.,0.,0.,1.,0.,0.,1.,0.,0.,1.;                             3P      3
S      1G      2D      4P      3                                        T      1
"""


class Layout(unittest.TestCase):
    def test_writer_columns(self):
        w = Writer()
        w.add(128, cylinder())
        rows = w.text().splitlines()
        self.assertEqual({len(r) for r in rows}, {80})
        self.assertEqual("".join(sorted({r[72] for r in rows})), "DGPST")
        for r in rows:
            int(r[73:80])
        p = [r for r in rows if r[72] == "P"]
        self.assertGreater(len(p), 2)
        self.assertTrue(all(r[64] == " " and int(r[65:72]) == 1 for r in p))

    def test_typed_by_hand(self):
        rows = [r if len(r) == 80 else self.fail("%d columns: %r" % (len(r), r))
                for r in BY_HAND.splitlines()]
        f = loads("\n".join(rows))
        self.assertEqual(f.warnings, [])
        self.assertEqual(f.units, ("millimetre", 1e-3))
        self.assertEqual(f.globals["max_coordinate"], "10.0")
        s = f.convert()
        self.assertEqual(s.problems, [])
        self.assertEqual(s.curves[1].name, "EDGE_1")
        self.assertEqual(s.curves[1].colour, (100, 0, 0))
        self.assertEqual(s.curves[1].shape._point(0.0), (1.0, 2.0, 3.0))
        self.assertEqual(s.curves[1].shape._point(1.0), (4.0, -0.5, 6.0))
        self.assertAlmostEqual(g.norm(s.curves[3].shape._point(0.37)), 1.0, 14)

    def test_global_fields(self):
        w = Writer(delim="/", end="#")
        w.add(110, [0., 0., 0., 1., 1., 1.])
        f = w.load()
        self.assertEqual(f.globals["file_name"], "a,b;c.igs")
        self.assertEqual(f.globals["model_date"], "20261222.120000")
        self.assertEqual(f.units, ("inch", 0.0254))
        self.assertEqual(f.warnings, [])
        w = Writer(lead=["", ""])                 # both delimiters left at default
        w.add(110, [0., 0., 0., 1., 1., 1.])
        self.assertEqual(w.load().globals["sender_product"], "test")

    def test_units(self):
        for units, name in (((3, "M"), "metre"), ((6, "M"), "metre"), ((4, "FT"), "foot")):
            w = Writer(units=units)
            w.add(110, [0., 0., 0., 1., 1., 1.])
            self.assertEqual(w.load().units[0], name)
        w = Writer(units=(1, "MM"))
        w.add(110, [0., 0., 0., 1., 1., 1.])
        self.assertIn("disagree", w.load().warnings[0])

    def test_numbers(self):
        for s, v in (("1.5D+2", 150), ("-.5d0", -.5), ("+3", 3), ("4.", 4), ("2E-1", .2)):
            self.assertEqual(iges.number(s), v)
        for s in ("nan", "inf", "1_0", "0x10", "1.0D999", "", "1,2", "9" * 70):
            with self.assertRaises(IgesError):
                iges.number(s)


class Shapes(unittest.TestCase):
    def test_surface(self):
        w = Writer()
        w.add(128, cylinder(u=(2., 5.), v=(-1., 1.)), label="CYL")
        s = w.load().convert()
        self.assertEqual(s.problems, [])
        c = s.surfaces[1].shape
        for i in range(11):
            for j in range(5):
                x, y, z = c._point(i/10, j/4)
                self.assertAlmostEqual(math.hypot(x, y), 1.0, 14)
                self.assertAlmostEqual(z, j/2, 14)
        self.assertEqual(c._point(1.0, 0.0), (0.0, 1.0, 0.0))

    def test_scale_and_axes(self):
        w = Writer()
        w.add(128, cylinder())
        c = w.load().convert(1/275.80, ("z", "x", "y")).surfaces[1].shape
        for a, b in zip(c._point(1.0, 1.0), (2/275.8, 0.0, 1/275.8)):
            self.assertAlmostEqual(a, b, 16)

    def test_arc(self):
        w = Writer()
        w.add(100, [5., 1., 1., 3., 1., 1., -1.])         # 270 degrees
        w.add(100, [0., 0., 0., 2., 0., 2., 0.])          # full circle
        w.add(100, [0., 0., 0., 2., 0., 0., 3.])          # unequal radii
        s = w.load().convert()
        a = s.curves[1].shape
        self.assertEqual((a._point(0.), a._point(1.)), ((3., 1., 5.), (1., -1., 5.)))
        for i in range(31):
            x, y, _ = a._point(i/30)
            self.assertAlmostEqual(math.hypot(x - 1, y - 1), 2.0, 13)
        x, y, _ = a._point(0.5)                            # goes round the left side
        self.assertAlmostEqual(x, 1 - math.sqrt(2), 12)
        self.assertAlmostEqual(s.curves[3].shape._point(0.5)[0], -2.0, 13)
        self.assertEqual([p[:2] for p in s.problems], [(5, 100)])

    def test_transforms(self):
        w = Writer()
        # Entry 1: quarter turn about z, then shift by 10 in x. Entry 3 lifts entry 1.
        w.add(124, [0., -1., 0., 10., 1., 0., 0., 0., 0., 0., 1., 0.], transform=3)
        w.add(124, [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 7.])
        w.add(110, [1., 0., 0., 2., 0., 0.], transform=1)
        w.add(124, [2., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.])
        w.add(110, [1., 0., 0., 2., 0., 0.], transform=7)
        w.add(124, [1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.], transform=11)
        w.add(110, [1., 0., 0., 2., 0., 0.], transform=11)
        s = w.load().convert()
        self.assertEqual(s.curves[5].shape._point(0.0), (10.0, 1.0, 7.0))
        self.assertEqual(s.curves[5].shape._point(1.0), (10.0, 2.0, 7.0))
        self.assertEqual({p[0] for p in s.problems}, {9, 13})
        self.assertIn("circle", s.problems[1][2])

    def test_colour(self):
        w = Writer()
        w.add(314, [10., 20., 30., h("sky")])
        w.add(110, [0., 0., 0., 1., 0., 0.], colour=-1)
        w.add(110, [0., 0., 0., 1., 0., 0.], colour=-3)
        s = w.load().convert()
        self.assertEqual(s.curves[3].colour, (10, 20, 30))
        self.assertIsNone(s.curves[5].colour)               # kept, and reported
        self.assertEqual([p[0] for p in s.problems], [5])

    def test_unsupported_is_reported(self):
        w = Writer()
        w.add(120, [1, 3, 0., 1.])
        w.add(5001, [1])
        w.add(110, [0., 0., 0., 1., 0., 0.], form=2)
        w.add(110, [0., 0., 0., 1., 0., 0.])
        s = w.load().convert()
        self.assertEqual(list(s.curves), [7])
        text = "\n".join(p[2] for p in s.problems)
        for part in ("surface of revolution (type 120", "unknown type (type 5001",
                     "form 2"):
            self.assertIn(part, text)


class Trimmed(unittest.TestCase):
    SQUARE = [(2.75, 0, 0), (4.25, 0, 0), (4.25, .5, 0), (2.75, .5, 0), (2.75, 0, 0)]

    def make(self, trim=126, wrapper=144):
        w = Writer()
        dep = "00010000"
        base = w.add(128, cylinder(u=(2., 5.)), status=dep)
        flat = (w.add(126, polyline(self.SQUARE), status="00010500") if trim == 126
                else w.add(trim, [1, 1], status=dep))
        space = w.add(126, polyline([(1, 0, 0), (0, 1, 0), (0, 1, 1), (1, 0, 0)]),
                      status=dep)
        shift = w.add(124, [1., 0., 0., 100., 0., 1., 0., 0., 0., 0., 1., 0.])
        if wrapper == 144:
            loop = w.add(142, [0, base, flat, space, 1], status=dep)
            w.add(144, [base, 1, 0, loop], transform=shift)
        else:
            loop = w.add(141, [1, 2, base, 1, space, 2, 1, flat], status=dep)
            w.add(143, [1, base, 1, loop], transform=shift)
        return w.load().convert(scale=2.0)

    def test_marked_and_placed(self):
        for wrapper in (144, 143):
            s = self.make(wrapper=wrapper)
            self.assertEqual((s.surfaces, s.curves, s.dependents, s.problems),
                             ({}, {}, {}, []))
            (item,) = s.trimmed.values()
            t = item.shape
            self.assertTrue(t.trimmed)
            self.assertNotIsInstance(t, g.Surface)
            for call in (t.point, t.normal, t.project):
                with self.assertRaises(iges.TrimmedSurfaceError):
                    call(0.5, 0.5)
            # Shift of 100 from the trimmed surface, then the scale of 2.
            self.assertEqual(t.base._point(0.0, 0.0), (202.0, 0.0, 0.0))
            self.assertEqual(t.outer.model[0]._point(0.0), (202.0, 0.0, 0.0))
            # Parameter curves become fractions of the base: 2.75 of 2..5 is 0.25.
            self.assertEqual(t.outer.parameter[0]._point(0.0)[:2], (0.25, 0.0))
            self.assertLess(g.dist(t.outer.parameter[0]._point(0.5), (.75, .5, 0)), 1e-15)
            self.assertEqual(t.outer.preferred, "parameter")
            self.assertEqual(t.outer.reversed_flags, (True,) if wrapper == 143 else ())

    def test_unreadable_curve(self):
        s = self.make(trim=104)
        (item,) = s.trimmed.values()
        self.assertEqual(item.shape.outer.parameter, [])
        self.assertIn("conic arc (type 104)", item.shape.problems[0])
        self.assertTrue(any("conic" in p[2] for p in s.problems))

    def test_composite_boundary(self):
        w = Writer()
        base = w.add(128, cylinder())
        a = w.add(110, [0., 0., 0., 1., 0., 0.])
        b = w.add(110, [1., 0., 0., 1., 1., 0.])
        inner = w.add(102, [1, b])
        chain = w.add(102, [2, a, inner])
        loop = w.add(142, [0, base, 0, chain, 2])
        w.add(144, [base, 1, 0, loop])
        s = w.load().convert(scale=2.0)
        (item,) = s.trimmed.values()
        self.assertEqual(item.shape.problems, [])
        self.assertEqual([(c._point(0.0), c._point(1.0)) for c in item.shape.outer.model],
                         [((0., 0., 0.), (2., 0., 0.)), ((2., 0., 0.), (2., 2., 0.))])
        self.assertEqual((s.curves, s.dependents), ({}, {}))

    def test_base_of_failed_trim_is_not_a_surface(self):
        w = Writer()
        w.add(128, cylinder())                        # marked independent, wrongly
        w.add(144, [1, 1, 5, 0])                      # record too short
        s = w.load().convert()
        self.assertEqual((s.surfaces, list(s.dependents)), ({}, [1]))
        self.assertEqual(len(s.problems), 2)

    def test_edge_of_base_as_boundary(self):
        w = Writer()
        w.add(128, cylinder())
        w.add(144, [1, 0, 0, 0])
        s = w.load().convert()
        self.assertIsNone(s.trimmed[3].shape.outer)


class Hostile(unittest.TestCase):
    def test_broken_records(self):
        cases = [(128, [10**9, 10**9, 3, 3, 0, 0, 0, 0, 0]), (126, [-5, 2, 0, 0, 0, 0]),
                 (126, ["x", 2]), (128, []), (110, [0., 0., 0., 1., 0.]),
                 (110, ["", 0., 0., 1., 0., 0.]), (110, ["99HA", 0.]),
                 (144, [99, 1, 0, 1]), (144, [1, 0, -4, 0]), (143, [1, 1, 10**8]),
                 (128, cylinder()[:-1])]
        for t, p in cases:
            w = Writer()
            w.add(t, p)
            s = w.load().convert()
            self.assertEqual((s.surfaces, s.curves, s.trimmed), ({}, {}, {}), (t, p))
            self.assertEqual(len(s.problems), 1, (t, p))

    def test_broken_files(self):
        w = Writer()
        w.add(110, [0., 0., 0., 1., 0., 0.])
        good = w.text()
        rows = good.splitlines()
        for bad in ("", "hello", "\x00\x01" * 200, good.replace("D      2", "Q      2"),
                    "\n".join(r for r in rows if r[72] != "P"),
                    "\n".join(r for r in rows if r[72:] != "D      2"),
                    "\n".join(reversed(rows))):
            with self.assertRaises(IgesError):
                loads(bad)
        cut = loads("\n".join(rows[:-1]))
        self.assertIn("cut short", cut.warnings[0])
        self.assertEqual(loads("".join(rows)).counts(), {(110, 0): 1})   # no line ends
        self.assertEqual(loads(good.replace("\n", "\r\n")).warnings, [])

    def test_command_line(self):
        w = Writer()
        w.add(128, cylinder(), label="A\x1b[2J")
        w.add(116, [0., 0., 0., 0])
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "a.igs")
            with open(path, "w", encoding="latin-1") as f:
                f.write(w.text())
            out = io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
                self.assertEqual(iges.main(["iges", path]), 0)
                self.assertEqual(iges.main(["iges", path + "x"]), 1)
                self.assertEqual(iges.main(["iges"]), 2)
        text = out.getvalue()
        self.assertNotIn("\x1b", text)
        for part in ("B-spline surface", "inch", "z  0 .. 2", "point (type 116"):
            self.assertIn(part, text)


if __name__ == "__main__":
    unittest.main()
