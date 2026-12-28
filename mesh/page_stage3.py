"""Builds figures/stage3/mesh/index.html from the SVG figures and grid.json. Run from the project folder."""
import json, re
D = "figures/stage3/mesh/"
rows = ""
for l in ("coarse", "medium", "fine"):
    g = json.load(open("grids/onera_m6/%s/grid.json" % l))
    rows += "<tr><td>%s</td><td>%s</td><td>%.3g</td><td>%.3f</td><td>%.1f°</td><td>%s</td></tr>" % (
        l, format(g["cells_total"], ","), g["first_cell_target"] * 1e6, g["largest_growth_ratio"],
        g["smallest_line_to_face_angle"]["value"], "passed" if g["pass"] else "FAILED")
figs = [
    ("surface", "Wing surface", "Cells get smaller toward the nose, the trailing edge and the tip."),
    ("tip_cap", "Rounded tip", "The tip follows NASA's round cap. Three patches cover it and meet without gaps."),
    ("nose_at_tip", "Nose of the tip", "Lines from the wing run onto the round cap here."),
    ("trailing_edge_at_tip", "Trailing edge of the tip", "The wing ends in a sharp 14 degree edge. One corner cell has that angle, and it is the only cell excused from the 20 degree limit."),
    ("symmetry_near", "Section at the wing root", "Lines should leave the surface at right angles and change size smoothly."),
    ("symmetry_leading_edge", "Leading edge at the root", "Cells here are about 0.1% of the chord long."),
    ("symmetry_trailing_edge", "Trailing edge at the root", "The orange line is the wake cut, where the upper and lower halves join."),
    ("cut_near", "Section halfway along the span", "The mesh keeps the same pattern along the wing."),
    ("wall", "First layers above the surface", "Height is strongly stretched in this picture."),
    ("quality_angle", "Cell angles", "90 degrees is ideal. The dashed lines are the limits in the plan."),
    ("quality_growth", "Growth between neighbouring layers", "The limit in the plan is 1.2 near the wall."),
]
body = ""
for f, t, c in figs:
    svg = re.sub(r"^<\?xml.*?\?>", "", open(D + f + ".svg").read()).strip()
    svg = svg.replace("View shock<", "Shock region<").replace("View trailing_edge_close<", "Trailing edge, closer<")
    body += "<section><h2>%s</h2><p>%s</p>%s</section>" % (t, c, svg)
open(D + "index.html", "w").write("""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>ONERA M6 wing mesh</title><style>:root{color-scheme:light}body{font:16px/1.5 -apple-system,sans-serif;color:#1a1a1a;background:#fff;max-width:960px;margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0 0 8px}h2{font-size:19px;margin:40px 0 4px}p{margin:0 0 12px}svg{width:100%%;height:auto;display:block}
.t{overflow-x:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:6px 16px 6px 0;border-bottom:1px solid #ddd;white-space:nowrap}</style>
<h1>ONERA M6 wing mesh, stage 3</h1><p>Four blocks around half of the wing; the other half is its mirror image. The surface is NASA's published M6 shape. The figures show the fine mesh. No flow has been computed on these meshes for this page.</p>
<div class="t"><table><tr><th>Size</th><th>Cells</th><th>First cell, millionths of root chord</th><th>Largest growth near wall</th><th>Smallest angle</th><th>Quality check</th></tr>%s</table></div>%s</html>""" % (rows, body))
