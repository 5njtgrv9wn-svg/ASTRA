#!/usr/bin/env python3
"""m6_shock.py GRID RUN [RUN ...]    (paths below grids/ and runs/; all runs on that mesh)
ONERA M6 at 3.06 degrees: pressure along the sections beside the wind tunnel and NASA's CFL3D with Spalart-Allmaras.
Main shock as in stage 3: steepest pressure rise behind x/c = 0.25. The error of the pressure needs no choice of a shock:
it is the typical (RMS) difference over all measuring points of a section, so a shifted shock raises it."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stage as S

exp, sa = S.data("onera_m6/cp_experiment_a306.csv"), S.data("onera_m6/cp_cf_cfl3d_sa.csv")
etas, most = sorted({r["eta"] for r in exp if r["eta"] <= 0.96}), max(r["cells"] for r in sa)


def nasa(e):
    N = [(r["x_c"], r["cp"]) for r in sa if r["eta"] == e and r["cells"] == most]
    k = max(range(len(N)), key=lambda i: N[i][0])    # nose, upper side, tail, lower side
    a, b = sorted(N[:k + 1]), sorted(N[k:])
    return {"upper": a, "lower": b} if sum(c for _, c in a) / len(a) < sum(c for _, c in b) / len(b) else {"upper": b, "lower": a}


E = {e: {n: sorted((r["x_c"], r["cp"]) for r in exp if r["eta"] == e and r["surface"] == n) for n in ("upper", "lower")} for e in etas}


def row(name, cut, extra=""):
    x = [S.steepest(cut[e]["upper"], 0.25) for e in etas]
    d = [S.rms([S.at(cut[e][n], p) - c for n in E[e] for p, c in E[e][n]]) for e in etas]
    print("%-28s" % name + " ".join("%.3f" % v for v in x) + "  | " + " ".join("%.3f" % v for v in d) + "  all %.4f  %s" % (S.rms(d), extra))
    return x, d


if __name__ == "__main__":
    print("%-28s" % "shock x/c | Cp error; span:" + " ".join("%.2f " % e for e in etas))
    print("%-28s" % "wind tunnel" + " ".join("%.3f" % S.steepest(E[e]["upper"], 0.25) for e in etas))
    row("NASA CFL3D SA, %.0f M cells" % (most / 1e6), {e: nasa(e) for e in etas})
    for run in sys.argv[2:]:
        F = json.load(open(os.path.join(S.RUNS, run, "forces.json")))
        c = S.wing_sections(run, os.path.join(S.ROOT, "grids", sys.argv[1]), [e * S.SPAN for e in etas])
        row("/".join(run.split("/")[1:]), {e: c[e * S.SPAN] for e in etas}, "CL %.5f CD %.5f %s" % (F["total"]["cl"], F["total"]["cd"], F["status"]))
