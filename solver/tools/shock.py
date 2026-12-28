#!/usr/bin/env python3
"""shock.py RUN...: upper-surface shock of an airfoil run from surface.csv (chord 1, free stream along x).
Shock position: largest pressure rise per length. Width: rise over that largest slope, where the rise is taken over
+-0.06 chord, so a perfectly sharp jump on the mesh has a width of about one cell."""
import csv, json, os, sys
for run in sys.argv[1:]:
    with open(os.path.join(run, "surface.csv")) as f:
        p = sorted((float(r["x"]), float(r["cp"])) for r in csv.DictReader(f) if float(r["z"]) > 0)
    s = [((b[1] - a[1]) / (b[0] - a[0]), 0.5 * (a[0] + b[0]), b[0] - a[0]) for a, b in zip(p, p[1:]) if 0.15 < a[0] < 0.9]
    top, x, h = max(s)
    near = [q for q in p if abs(q[0] - x) < 0.06]
    rise = max(c for _, c in near) - min(c for _, c in near)
    with open(os.path.join(run, "forces.json")) as f:
        F = json.load(f)
    print("%-36s %-9s CL %.5f CD %.6f  CP min %.4f  shock x %.4f width %.4f (%.1f cells)" %
          (os.path.basename(run), F["status"], F["total"]["cl"], F["total"]["cd"], min(c for _, c in p), x, rise / top, rise / top / h))
