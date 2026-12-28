"""Builds every airfoil mesh into mesh/bin/test_grids and requires the quality gate to pass."""
import os, subprocess, sys
os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../.."))
out, bad = "mesh/bin/test_grids", 0
for case in ("naca0012", "rae2822"):
    for level in ("coarse", "medium", "fine"):
        subprocess.run(["mesh/bin/gen2d", case, level, out], check=True, stdout=subprocess.DEVNULL)
        r = subprocess.run(["mesh/bin/check", "%s/%s/%s" % (out, case, level)], capture_output=True, text=True)
        ok = r.returncode == 0 and "GATE PASSED" in r.stdout
        bad += not ok
        print(r.stdout.strip().splitlines()[-1] if r.stdout else r.stderr)
for level in ("coarse", "medium", "fine"):  # the second multi-block layout, made from the C-meshes above
    subprocess.run(["mesh/bin/oc2d", "%s/rae2822/%s" % (out, level), "%s/rae2822_oc/%s" % (out, level)], check=True, stdout=subprocess.DEVNULL)
    r = subprocess.run(["mesh/bin/check", "%s/rae2822_oc/%s" % (out, level)], capture_output=True, text=True)
    ok = r.returncode == 0 and "GATE PASSED" in r.stdout
    bad += not ok
    print(r.stdout.strip().splitlines()[-1] if r.stdout else r.stderr)
sys.exit(bad > 0)
