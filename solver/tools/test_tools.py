#!/usr/bin/python3
"""Tests of everything in this folder. Takes a few seconds: test_tools.py [--keep DIR]
--keep leaves the test figures and the sample report in DIR for looking at."""
import array, contextlib, io, json, math, os, shutil, struct, sys, tempfile
import xml.etree.ElementTree as ET
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import checkgrid, mms_source, plots, report, testgrids

ROOT = report.ROOT


def make(*args):
    with contextlib.redirect_stdout(io.StringIO()):
        testgrids.main([str(a) for a in args])


def raises(fn, *a, **k):
    try:
        with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
            fn(*a, **k)
    except (Exception, SystemExit):
        return True
    return False


def test_checker(t):
    n, bad = checkgrid.self_test()
    assert not bad, bad
    return "%d broken meshes rejected" % n


def test_grids(t):
    make("box", "--out", t + "/box", "--cells", 6, 5, 4)
    make("box", "--out", t + "/wavy", "--cells", 9, 8, 7, "--wavy", 0.03, "--stretch", 1.2)
    make("box", "--out", t + "/box2d", "--cells", 12, 10, 1, "--wavy", 0.03, "--two-d")
    make("bump", "--out", t + "/bump")
    make("bump", "--out", t + "/bump_wall", "--wall")
    make("naca0012", "--out", t + "/naca")
    for g, vol in (("box", 1), ("wavy", None), ("box2d", None), ("bump", None), ("bump_wall", None), ("naca", None)):
        r = checkgrid.check(t + "/" + g, quiet=True)
        assert vol is None or abs(r["total_volume"] - vol) < 1e-12
    return "box, wavy box, 2-D box, bump, bump with wall, NACA 0012"


def test_plate(t):
    pts = {}
    for n in (34, 68, 136, 272):
        make("plate", "--cells", n, "--out", "%s/plate%d" % (t, n))
        r = checkgrid.check("%s/plate%d" % (t, n), quiet=True)
        (d,), (xyz,) = checkgrid.load_points("%s/plate%d/grid.x" % (t, n))
        assert d == (n + 1, n * 12 // 17 + 1, 2) and r["cells"] == n * n * 12 // 17
        pts[n] = d, xyz
        rows = [l.split() for l in open("%s/plate%d/grid.nmf" % (t, n)) if l.startswith("WALL")]
        assert len(rows) == 1
        first, last = int(rows[0][5]), int(rows[0][6])
        assert last - first == n * 14 // 17 and xyz[0][first - 1] == 0.0 and xyz[0][last - 1] == 2.0 and xyz[0][0] == -0.33333
        assert json.load(open("%s/plate%d/grid.json" % (t, n)))["wall_names"] == ["plate"]
    for n in (34, 68, 136):
        (a, b, _), c = pts[n]
        (A, B, _), f = pts[2 * n]
        for k in range(2):
            for j in range(b):
                for i in range(a):
                    p, q = i + a * (j + b * k), 2 * i + A * (2 * j + B * k)
                    assert all(c[m][p] == f[m][q] for m in range(3)), "levels are not nested"
    return "4 levels, nested bit for bit"


def test_split(t):
    """Same points, same volume, every orientation; the checker verifies all joins independently."""
    seen = 0
    for src, blocks, seeds in (("wavy", 7, range(6)), ("naca", 5, range(3)), ("box2d", 6, range(6))):
        whole = checkgrid.check(t + "/" + src, quiet=True)
        dims, points = checkgrid.load_points(t + "/" + src + "/grid.x")
        original = set(zip(*points[0]))
        for s in seeds:
            out = "%s/%s_split%d" % (t, src, s)
            make("split", "--grid", t + "/" + src, "--out", out, "--blocks", blocks, "--random", s)
            r = checkgrid.check(out, quiet=True)
            assert r["blocks"] == blocks and r["cells"] == whole["cells"]
            assert abs(r["total_volume"] / whole["total_volume"] - 1) < 1e-12
            got = set()
            for b in checkgrid.load_points(out + "/grid.x")[1]:
                got |= set(zip(*b))
            assert got == original, "points changed"
            seen += 1
    # all 24 rotations of the second of two blocks
    turns = 0
    for p in ("ijk", "ikj", "jik", "jki", "kij", "kji"):
        for g in range(8):
            text = ",".join(("-" if g >> n & 1 else "") + c for n, c in enumerate(p))
            if testgrids.right_handed(testgrids.parse_orient(text)):
                make("split", "--grid", t + "/wavy", "--out", t + "/turn", "--cut", "1:i:4", "--orient", "2:" + text)
                checkgrid.check(t + "/turn", quiet=True)
                turns += 1
            else:
                assert raises(testgrids.main, ["split", "--grid", t + "/wavy", "--out", t + "/no", "--cut", "1:i:4", "--orient", "2:" + text])
    assert turns == 24
    # splitting a mesh that already has rotated joins
    make("split", "--grid", t + "/naca_split1", "--out", t + "/twice", "--blocks", 11, "--random", 9)
    checkgrid.check(t + "/twice", quiet=True)
    return "%d random splits, 24 rotations, 1 split of a split" % seen


def test_mms(t):
    assert open(mms_source.TARGET).read() == mms_source.header(), "mms_generated.h is out of date"
    fd, cpp = mms_source.check(t)
    assert fd < 1e-8 and cpp < 1e-13, (fd, cpp)
    for two in (0, 1):
        assert abs(mms_source.source(0.3, 0.4, 0.6, mms_source.params(1), two)[0]) < 1e-14
    return "finite differences %.1e, C++ %.1e" % (fd, cpp)


def fake_run(t, name="run", status="converged"):
    """A made-up run on the NACA test mesh. Invented numbers, for drawing only."""
    run = t + "/" + name
    os.makedirs(run)
    (d,), (p,) = checkgrid.load_points(t + "/naca/grid.x")
    ni, nj = d[0] - 1, d[1] - 1
    with open(run + "/history.csv", "w") as f:
        f.write("iter, res_rho, res_mom, res_energy, res_k, res_omega, cl, cd, cd_pressure, cd_friction, cm, alpha\n")
        for n in range(1, 5001):
            e = 10 ** (-n / 900) + 2e-6
            f.write(", ".join("%g" % v for v in (n, e, 2 * e * (1 + 0.3 * math.sin(n / 40)), 0.5 * e, 8 * e, 30 * e,
                                                 1.07 - math.exp(-n / 400), 0.0123 + 0.2 * math.exp(-n / 300), 0.006, 0.0063, 0, 10)) + "\n")
    with open(run + "/surface.csv", "w") as f:
        f.write("wall_name,x,y,z,cp,cf,yplus\n")
        for i in range(32, ni - 32):
            x, z = 0.5 * (p[0][i] + p[0][i + 1]), 0.5 * (p[2][i] + p[2][i + 1])
            f.write("airfoil,%g,0.5,%g,%g,%g,%g\n" % (x, z, 1 - 4 * math.sqrt(max(x, 0)) * (1 - x) - 14 * z, 0.004 * (1 - 0.4 * x), 0.5))
    data = {v: array.array("f") for v in ("rho", "u", "v", "w", "dp", "k", "omega", "mut")}
    for j in range(nj):
        for i in range(ni):
            a = i + (ni + 1) * j
            x, z = 0.5 * (p[0][a] + p[0][a + ni + 2]) - 0.3, 0.5 * (p[2][a] + p[2][a + ni + 2])
            q = math.exp(-3 * (x * x + (z - 0.15) ** 2)) - 0.6 * math.exp(-8 * ((x + 0.35) ** 2 + (z + 0.1) ** 2))
            for v, value in (("rho", 1), ("u", 0.15 * (1 + 0.6 * q)), ("v", 0), ("w", 0), ("dp", -1.5 * q * 0.5 * 0.15 ** 2),
                             ("k", 0), ("omega", 1), ("mut", 1e-6 * (1 + q * q))):
                data[v].append(value)
    write_fields(run, [(ni, nj, 1)], data)
    json.dump({"status": status, "iterations": 5000, "time_seconds": 12.3, "equations": "compressible", "precision": "single",
               "device": "gpu", "commit": "test"}, open(run + "/status.json", "w"))
    json.dump({"total": {"cl": 1.07, "cd": 0.0123}}, open(run + "/forces.json", "w"))
    return run


def write_fields(run, dims, data):
    """layout of core/run.cpp"""
    json.dump({"type": "float32", "order": "variable, block, k, j, i (i fastest); interior cells only", "variables": list(data),
               "blocks": [{"cells": list(d)} for d in dims],
               "units": {"rho_inf": 1, "speed": 0.15, "p_inf": 1 / 1.4, "mu_inf": 1e-6, "gamma": 1.4, "equations": "compressible"}},
              open(run + "/fields.json", "w"))
    with open(run + "/fields.bin", "wb") as f:
        for v in data.values():
            v.tofile(f)


def test_plots(t):
    run = fake_run(t)
    with open(t + "/invented_cp.csv", "w") as f:
        f.write("# invented\nx,cp\n" + "".join("%g,%g\n" % (x / 10, 1 - 4 * math.sqrt(x / 10) * (1 - x / 10)) for x in range(1, 10)))
    made, problems = plots.plot_run(run, t + "/plots", t + "/naca", cp_ref=t + "/invented_cp.csv")
    assert not problems, problems
    names = {os.path.basename(f) for f, _ in made}
    assert names == {"residuals.svg", "cl_history.svg", "cd_history.svg", "cp.svg", "cf.svg", "yplus.svg", "map_mach.svg", "map_cp.svg", "map_mut_ratio.svg"}, names
    ref = ROOT + "/data/flat_plate/cf_cfl3d_sstv.csv"
    if os.path.exists(ref):
        with contextlib.redirect_stdout(io.StringIO()):
            plots.main(["trend", "--out", t + "/plots/trend.svg", "--y", "cf", "--ref", ref, "--ours", "816,0.0025", "3264,0.0026", "13056,0.00265"])
    # hard cases: one point, constant, zeros on a log axis, not-a-number, empty
    plots.line_chart(t + "/plots/odd.svg", "Constant <&> odd", "x", "y", [("a", [(1, 5.0), (2, 5.0)]), ("b", [(1, math.nan), (2, 5.0)])])
    plots.line_chart(t + "/plots/log.svg", "Log", "x", "y", [("a", [(1, 0.0), (2, 1e-3), (3, 2e-3)])], ylog=True, limits=[("limit 0.0015", 0.0015)])
    assert "not drawn" in open(t + "/plots/log.svg").read()
    assert raises(plots.line_chart, t + "/plots/none.svg", "None", "x", "y", [("a", [])])
    assert raises(plots.line_chart, t + "/plots/many.svg", "Many", "x", "y", [("a", [(0, 1), (1, 2)])] * 7)
    bad = array.array("f", [1.0, math.nan, 3.0, 4.0])
    g = [0.0, 1.0, 2.0] * 3
    plots.cell_map(t + "/plots/nan.svg", "Broken cell", [(2, 2, g, [0.0] * 3 + [1.0] * 3 + [2.0] * 3, bad)], "value")
    assert "1 cell without a valid number" in open(t + "/plots/nan.svg").read()
    for f in os.listdir(t + "/plots"):
        ET.parse(t + "/plots/" + f)
    # the raster: four cells, colours in the right corners (row 0 is the top)
    seen = {}
    real = plots.png
    plots.png = lambda w, h, pix, pal: seen.update(w=w, h=h, pix=bytes(pix), pal=pal) or real(w, h, pix, pal)
    try:
        plots.cell_map(t + "/plots/four.svg", "Four", [(2, 2, g, [0.0] * 3 + [1.0] * 3 + [2.0] * 3, [1.0, 2.0, 3.0, 4.0])], "value")
    finally:
        plots.png = real
    w, h, pix = seen["w"], seen["h"], seen["pix"]
    at = lambda fx, fy: pix[int(fy * h) * w + int(fx * w)]
    assert 0 < at(.25, .75) < at(.75, .75) < at(.25, .25) < at(.75, .25) and 0 not in pix, "cells misplaced or gaps"
    # two blocks: the file holds each variable over all blocks before the next variable
    os.makedirs(t + "/two")
    names = ("rho", "u", "v", "w", "dp", "k", "omega", "mut")
    write_fields(t + "/two", [(2, 1, 1), (1, 1, 1)], {v: array.array("f", [m + 1, m + 1.25, m + 1.5]) for m, v in enumerate(names)})
    (_, a), (_, b) = plots.read_fields(t + "/two")
    assert list(a["u"]) == [2, 2.25] and list(b["u"]) == [2.5] and list(b["mut"]) == [8.5]
    assert abs(b["cp"][0] - 5.5 / (0.5 * 0.15 ** 2)) < 1e-9
    assert abs(b["mach"][0] - math.sqrt((2.5 ** 2 + 3.5 ** 2 + 4.5 ** 2) / (1.4 * (1 / 1.4 + 5.5) / 1.5))) < 1e-9
    # missing and damaged files are reported
    made, problems = plots.plot_run(t + "/nothing", t + "/plots2", t + "/naca")
    assert not made and len(problems) == 3
    return "%d figures" % len(os.listdir(t + "/plots"))


def test_report(t):
    J = lambda **c: report.judge(c)[0]
    assert J(status="pass") == "not run" and J(status="pass", value=None) == "not run" and J(status="pass", value="") == "not run"
    assert J(status="pass", value=math.nan) == "fail" and J(status="pass", value=math.inf) == "fail"
    assert J(status="pass", value=1.0, max=0.5) == "fail" and J(status="pass", value=1.0, min=0.5) == "pass"
    assert J(value=1.0) == "not run" and J(value=1.0, max=2) == "pass" and J(value="ok", max=2) == "not run"
    assert J(value=1.0, status="ok") == "not run" and J(value=0, status="pass") == "pass" and J() == "not run"
    assert J(value=1.0, status="fail", max=2) == "fail" and J(value=1.0, status="not run", max=2) == "not run"
    assert J(value=1.0, status="pass", max=math.nan) == "not run" and J(status="fail") == "fail"
    for s in report.TITLES:
        assert report.verdict(report.merge_checks(s, []))[0] == "not run"
        ids = [i for i, _, _ in report.REQUIRED[s] + report.EVERY]
        assert len(ids) == len(set(ids))
        full = [{"id": i, "value": 1, "status": "pass"} for i in ids]
        assert report.verdict(report.merge_checks(s, full))[0] == "pass"
        assert report.verdict(report.merge_checks(s, full[1:]))[0] == "not run"
    assert raises(report.merge_checks, "0", [{"id": "a"}, {"id": "a"}]) and raises(report.merge_checks, "0", {"a": 1})
    out = t + "/stage"
    os.makedirs(out + "/mesh")
    shutil.copy(t + "/plots/nan.svg", out + "/mesh/wall region.svg")
    broken = fake_run(t, "blown_up", "diverged")
    os.remove(broken + "/surface.csv")
    page = report.build("1", [{"id": "comp_cl_10", "value": 1.0712, "min": 1.0562, "max": 1.0994},
                              {"id": "comp_cd_10", "status": "pass"},
                              {"id": "comp_cd_15", "value": 0.031, "max": 0.024, "status": "pass"},
                              {"name": "Extra <check>", "limit": "none", "value": "seen", "status": "pass"}],
                        [(t + "/run", t + "/naca"), (broken, None)], out)
    html = open(page, encoding="utf-8").read()
    assert html.count("Passed</span>") == 2 and html.count("Failed</span>") == 2, "verdict count"    # with the banner
    assert "Extra &lt;check&gt;" in html and "failed (blew up)" in html and "surface.csv: missing" in html and "wall%20region.svg" in html
    row = html[html.index("blown_up", html.index("Calculations")):]
    assert "1.07" not in row[:row.index("</tr>")], "forces of a failed run must not be shown"
    return "verdict rules and one sample page"


def main():
    keep = sys.argv[2] if len(sys.argv) == 3 and sys.argv[1] == "--keep" else None
    t = keep or tempfile.mkdtemp(prefix="tools")
    if keep:
        os.makedirs(keep)          # refuses to reuse a folder
    failed = 0
    try:
        for fn in (test_checker, test_grids, test_plate, test_split, test_mms, test_plots, test_report):
            try:
                print("ok    %-8s %s" % (fn.__name__[5:], fn(t)))
            except Exception as e:
                failed += 1
                import traceback
                traceback.print_exc()
                print("FAIL  %s: %s" % (fn.__name__[5:], e))
    finally:
        if not keep:
            shutil.rmtree(t)
    print("%d failed" % failed if failed else "all passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
