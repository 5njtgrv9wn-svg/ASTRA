"""Builds figures/stage4/mesh/crm_wb/index.html from the SVG figures and grid.json. Run from the project folder."""
import json, re
D = "figures/stage4/mesh/crm_wb/"
rows = ""
for l in ("coarse", "medium", "fine"):
    g = json.load(open("grids/crm_wb_v2/%s/grid.json" % l))
    rows += "<tr><td>%s</td><td>%s</td><td>%.3g</td><td>%.3f</td><td>%.1f°</td><td>%s</td></tr>" % (
        l, format(g["cells_total"], ","), g["first_cell_target"] * 1e6, g["largest_growth_ratio"],
        g["smallest_interior_angle_deg"], "passed" if g["pass"] else "FAILED")
figs = [
    ("v2/surface", "Airplane surface", "Half of the airplane; the other half is its mirror image."),
    ("v2/nose_fine", "Fuselage nose, fine mesh", "The first version had cells of up to 0.11 wing chords here. They are now 0.03."),
    ("v2/nose_fine_before", "The same nose in the first version", "Kept for comparison."),
    ("v2/tail_fine", "Fuselage tail, fine mesh", "The longest cell next to the tail edge went from 0.23 to 0.06 wing chords."),
    ("v2/tail_fine_before", "The same tail in the first version", "Kept for comparison."),
    ("wing_root", "Where the wing meets the body", "Lines run around the wing and spread out over the body."),
    ("wing_body_corner", "Corner between wing and body", "Cells are thin against both walls."),
    ("surface_tip", "Outer end of the wing", "Lines from the wing run onto the rounded tip."),
    ("tip_cap", "Rounded tip", "The lowest angles of the whole mesh are at its trailing edge."),
    ("v2/symmetry_near", "Section through the middle of the body", "The black outline is the body as the mesh sees it. The orange lines are joins between blocks."),
    ("cut_near", "Section through the wing", "Lines should leave the surface at right angles and change size smoothly."),
    ("wall", "First layers above the surface", "Height is strongly stretched in this picture."),
    ("v2/quality_angle", "Cell angles", "90 degrees is ideal. The dashed lines are the limits in the plan."),
    ("v2/quality_growth", "Growth between neighbouring layers", "The limit in the plan is 1.2 near the wall."),
]
body = ""
for f, t, c in figs:
    svg = re.sub(r"^<\?xml.*?\?>", "", open(D + f + ".svg").read()).strip()
    svg = svg.replace("View shock<", "Shock region<").replace("View trailing_edge_close<", "Trailing edge, closer<")
    body += "<section><h2>%s</h2><p>%s</p>%s</section>" % (t, c, svg)
open(D + "index.html", "w").write("""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>NASA airplane mesh</title><style>:root{color-scheme:light}body{font:16px/1.5 -apple-system,sans-serif;color:#1a1a1a;background:#fff;max-width:960px;margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0 0 8px}h2{font-size:19px;margin:40px 0 4px}p{margin:0 0 12px}svg{width:100%%;height:auto;display:block}
.t{overflow-x:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:6px 16px 6px 0;border-bottom:1px solid #ddd;white-space:nowrap}</style>
<h1>NASA airplane mesh, wing and body, stage 4</h1><p>Four blocks around half of NASA's Common Research Model, without the horizontal tail. This is the second version, with shorter cells at the nose and tail of the body. Unless a title says fine, the figures show the coarse mesh; those of the wing and its tip come from the first version, where the mesh is practically the same. No flow has been computed on the second version yet.</p>
<div class="t"><table><tr><th>Size</th><th>Cells</th><th>First cell, millionths of wing chord</th><th>Largest growth near wall</th><th>Smallest angle</th><th>Quality check</th></tr>%s</table></div>%s</html>""" % (rows, body))
