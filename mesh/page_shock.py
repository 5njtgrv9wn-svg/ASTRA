"""Builds figures/stage3/mesh/shock/index.html, the M6 mesh with cells gathered at the shocks. Run from the project folder."""
import json, re
D = "figures/stage3/mesh/shock/"
near = {"coarse": ("1.80", "0.85"), "medium": ("1.35", "0.64"), "fine": ("0.90", "0.42")}   # percent of the chord, from the grids
rows = ""
for l in ("coarse", "medium", "fine"):
    g = json.load(open("grids/onera_m6_shock/%s/grid.json" % l))
    rows += "<tr><td>%s</td><td>%s</td><td>%s%%</td><td>%s%%</td><td>%s</td></tr>" % (l, format(g["cells_total"], ","), *near[l], "passed" if g["pass"] else "FAILED")
figs = [
    ("surface", "Wing from above, new mesh", "The dark bands follow the two shock waves. They merge toward the tip, as the shocks do in the computed flow."),
    ("surface_before", "Wing from above, old mesh", "Kept for comparison."),
    ("section", "Section at 66% of the span, new mesh", "The fine band continues away from the surface."),
    ("section_before", "The same section, old mesh", "Kept for comparison."),
    ("surface_tip", "Tip", "The band runs onto the rounded tip."),
    ("quality_angle", "Cell angles", "90 degrees is ideal. The dashed lines are the limits in the plan."),
    ("quality_growth", "Growth between neighbouring layers", "The limit in the plan is 1.2 near the wall."),
]
body = "".join("<section><h2>%s</h2><p>%s</p>%s</section>" % (t, c, re.sub(r"^<\?xml.*?\?>", "", open(D + f + ".svg").read()).strip()) for f, t, c in figs)
open(D + "index.html", "w").write("""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>M6 wing mesh, finer at the shocks</title><style>:root{color-scheme:light}body{font:16px/1.5 -apple-system,sans-serif;color:#1a1a1a;background:#fff;max-width:960px;margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0 0 8px}h2{font-size:19px;margin:40px 0 4px}p{margin:0 0 12px}svg{width:100%%;height:auto;display:block}
.t{overflow-x:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:6px 16px 6px 0;border-bottom:1px solid #ddd;white-space:nowrap}</style>
<h1>ONERA M6 wing mesh, finer at the shock waves</h1><p>The cell counts are the same as before. Cells were moved from the rest of the wing to the shocks, whose places come from the pressure of the finished stage 3 computation. Between the bands the fine mesh now has cells of up to 1.5%% of the chord. No flow has been computed on these meshes yet.</p>
<div class="t"><table><tr><th>Size</th><th>Cells</th><th>Cell at the main shock, before</th><th>Now</th><th>Quality check</th></tr>%s</table></div>%s</html>""" % (rows, body))
