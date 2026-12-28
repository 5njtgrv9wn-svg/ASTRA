#!/usr/bin/env python3
"""Additional NACA 0012 polar at the exact incidences in the tripped Ladson measurements."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "data/naca0012/forces_ladson_80grit.csv"
ANGLES = (-4.04, 2.05, 6.09, 8.30, 12.12, 14.22)
LEVELS = ("coarse", "medium", "fine")
# Additional engineering checks chosen before computing this polar. Use an
# absolute lift tolerance near zero and compare drag in its original units.
LIFT_ERROR, DRAG_ERROR = 0.055, 0.15


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--levels", nargs="+", choices=LEVELS, default=LEVELS)
    p.add_argument("--model", choices=("SSTm", "SA"), default="SSTm")
    p.add_argument("--device", choices=("gpu", "cpu"), default="gpu")
    p.add_argument("--out", type=Path, required=True, help="new work folder for case files, runs and polar.csv")
    p.add_argument("--summary-only", action="store_true", help="read existing runs without overwriting them")
    a = p.parse_args()
    a.out = a.out.resolve()
    if not a.summary_only:
        a.out.mkdir(parents=True, exist_ok=False)
    with SOURCE.open() as fp:
        data = {float(r["alpha_deg"]): r for r in csv.DictReader(t for t in fp if not t.startswith("#"))}
    case = json.loads((ROOT / "cases/naca0012_a10_comp.json").read_text())
    case["turbulence"]["model"] = a.model
    if not a.summary_only:
        subprocess.run(["make", "-s", "-C", "solver"], cwd=ROOT, check=True)
    bad = 0
    with (a.out / "polar.csv").open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow("level,cells,model,device,alpha_deg,cl,cl_exp,delta_cl,cd,cd_exp,delta_cd_pct,status,iterations,within_limits".split(","))
        for level in a.levels:
            grid = ROOT / "grids/naca0012" / level
            if not a.summary_only and not (grid / "grid.json").exists():
                subprocess.run(["tools/grids.sh", "1", level], cwd=ROOT, check=True)
            for alpha in ANGLES:
                name = "naca0012_%+.2f" % alpha
                dest = a.out / level / name
                src = a.out / (name + ".json")
                if not a.summary_only:
                    case.update(name=name, alpha_deg=alpha)
                    src.write_text(json.dumps(case, indent=2) + "\n")
                    dest.mkdir(parents=True, exist_ok=False)
                    with (dest / "log").open("w") as log:
                        ret = subprocess.run([ROOT/"solver/bin/cfd", "--case", src, "--grid", grid, "--out", dest,
                                              "--device", a.device, "--max-iter", "12000"],
                                             stdout=log, stderr=subprocess.STDOUT, cwd=ROOT)
                        if ret.returncode not in (0, 3, 4):
                            raise RuntimeError(f"solver failed, see {dest}/log")
                s = json.loads((dest / "status.json").read_text())
                forces = json.loads((dest / "forces.json").read_text())["total"]
                cl, cd = forces["cl"], forces["cd"]
                le, de = float(data[alpha]["cl"]), float(data[alpha]["cd"])
                dl, dd = cl - le, cd/de - 1
                ok = s["status"] == "converged" and abs(dl) <= LIFT_ERROR and abs(dd) <= DRAG_ERROR
                bad += int(not ok)
                row = [level, s["cells"], s["turbulence"], s["device"], alpha, cl, le, round(dl,9), cd, de,
                       round(100*dd,5), s["status"], s["iterations"], "pass" if ok else "fail"]
                out.writerow(row)
                f.flush()
                print(*row, flush=True)
    print("Outside the preselected limits:", bad, "of", len(ANGLES)*len(a.levels))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
