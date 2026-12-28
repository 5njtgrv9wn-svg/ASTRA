#!/usr/bin/env python3
"""Every converged run on the fine RAE 2822 mesh beside the wind tunnel. Pressure error as in stage 2a (points at the shock left
out), then without the nose point whose sign looks wrong in NASA's file, then over all points, shock included."""
import glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stage as S

ref = {r["quantity_source"]: r for r in S.data("rae2822/integrated_values.csv")}["measured_integrated"]
lo, hi, exp = ref["shock_x_min"] - S.AWAY, ref["shock_x_max"] + S.AWAY, S.data("rae2822/cp_experiment.csv")
E = {n: sorted((r["x"], r["cp"]) for r in exp if r["surface"] == n) for n in ("upper", "lower")}
print("measured shock %.4f, between %.3f and %.3f; CL 0.743\n%-22s %7s %8s %7s %7s | %7s %7s %7s" %
      (S.steepest(E["upper"]), ref["shock_x_min"], ref["shock_x_max"], "run", "CL", "CD", "shock", "off", "stage2a", "no nose", "all"))
for d in sorted(glob.glob(os.path.join(S.RUNS, "rae2822/fine/*"))):
    run = os.path.relpath(d, S.RUNS); s = S.load(run)
    if not s or s["status"] != "converged":
        print("%-22s %s" % (os.path.basename(d), s and s["status"])); continue
    o = S.surface(run); x = S.steepest(o["upper"])
    every = [(n, p, S.at(o[n], p) - c) for n in E for p, c in E[n]]
    away = [q for q in every if q[0] == "lower" or not lo <= q[1] <= hi]
    bad = max(away, key=lambda q: abs(q[2]))
    print("%-22s %7.4f %8.5f %7.4f %+7.4f | %7.4f %7.4f %7.4f" % (os.path.basename(d), s["cl"], s["cd"], x, x - S.steepest(E["upper"]),
          S.rms([q[2] for q in away]), S.rms([q[2] for q in away if q is not bad]), S.rms([q[2] for q in every if q is not bad])))
