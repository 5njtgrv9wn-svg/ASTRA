"""Builds figures/stage4/mesh/crm_wbt/index.html from the SVG figures and grid.json. Run from the project folder."""
import json, re
D = "figures/stage4/mesh/crm_wbt/"
rows = ""
for l in ("coarse", "medium", "fine"):
    g = json.load(open("grids/crm_wbt/%s/grid.json" % l))
    rows += "<tr><td>%s</td><td>%s</td><td>%.3g</td><td>%.3f</td><td>%.1f°</td><td>%s</td></tr>" % (
        l, format(g["cells_total"], ","), g["first_cell_target"] * 1e6, g["largest_growth_ratio"],
        g["smallest_interior_angle_deg"], "passed" if g["pass"] else "FAILED")
figs = [
    ("surface", "Airplane surface with tail", "Half of the airplane; the other half is its mirror image. Every third line is drawn."),
    ("surface_aft_fine", "Rear body and tail", "The lines wrap around the tail and spread out over the body."),
    ("tail_root_nose_fine", "Front of the tail where it meets the body", "Lines should bend smoothly around the nose."),
    ("tail_root_edge_fine", "Rear corner between tail and body", "The tail ends in a thin blunt edge, 0.002 wing chords thick."),
    ("tail_section_side_fine", "Section around the tail", "Seen from the side. Cells are thin against the tail surface."),
    ("tail_tip_nose_fine", "Tail tip, front", "Neighbouring cells along the span differ by a factor of 4 to 5 here. This is a weak spot."),
    ("tail_tip_edge_fine", "Tail tip, rear end", "Away from the wall, layers grow abruptly here. This is also a weak spot."),
    ("body_tail_edge_fine", "Rear end of the body", "New layers wrap around this edge to make room for the tail."),
    ("symmetry_aft_fine", "Section through the middle, behind the body", "Lines should leave the body at right angles and change size smoothly."),
    ("symmetry_domain", "Whole region", "The outer edge is 100 wing chords away."),
    ("quality_angle", "Cell angles", "90 degrees is ideal. The dashed lines are the limits in the plan."),
    ("quality_growth", "Growth between neighbouring layers", "The limit in the plan is 1.2 near the wall."),
]
body = ""
for f, t, c in figs:
    svg = re.sub(r"^<\?xml.*?\?>", "", open(D + f + ".svg").read()).strip()
    body += "<section><h2>%s</h2><p>%s</p>%s</section>" % (t, c, svg)
open(D + "index.html", "w").write("""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>NASA airplane mesh with tail</title><style>:root{color-scheme:light}body{font:16px/1.5 -apple-system,sans-serif;color:#1a1a1a;background:#fff;max-width:960px;margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0 0 8px}h2{font-size:19px;margin:40px 0 4px}p{margin:0 0 12px}svg{width:100%%;height:auto;display:block}
.t{overflow-x:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:6px 16px 6px 0;border-bottom:1px solid #ddd;white-space:nowrap}</style>
<h1>NASA airplane mesh with horizontal tail, stage 4</h1><p>Eighteen blocks around half of NASA's Common Research Model with wing, body and horizontal tail. The figures show the fine mesh. To stay below 5 million cells, the fine mesh has 20%% fewer cells around the wing than the fine mesh without tail. No flow has been computed on these meshes yet.</p>
<div class="t"><table><tr><th>Size</th><th>Cells</th><th>First cell, millionths of wing chord</th><th>Largest growth near wall</th><th>Smallest angle</th><th>Quality check</th></tr>%s</table></div>%s</html>""" % (rows, body))
