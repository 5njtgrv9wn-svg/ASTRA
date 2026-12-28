"""Builds figures/stage2/mesh/index.html from the SVG figures and grid.json. Run from the project folder."""
import json, re
D = "figures/stage2/mesh/"
rows = ""
for l in ("coarse", "medium", "fine"):
    g = json.load(open("grids/rae2822/%s/grid.json" % l))
    ni, nj, _ = g["block_points"][0]
    rows += "<tr><td>%s</td><td>%d × %d = %s</td><td>%.3g</td><td>%.3f</td><td>%.1f°</td><td>%s</td></tr>" % (
        l, ni - 1, nj - 1, format(g["cells_total"], ","), g["first_cell_target"] * 1e6, g["largest_growth_ratio"],
        g["smallest_line_to_face_angle"]["value"], "passed" if g["pass"] else "FAILED")
figs = [
    ("near", "Around the airfoil", "The upper surface has more lines in the middle, where the shock wave is expected."),
    ("shock", "Shock region on the upper surface", "Between 45% and 65% of the chord the cells are 0.4% of the chord long. The solver can move them to the real shock position later."),
    ("leading_edge", "Leading edge", "Cells here are about 0.1% of the chord long."),
    ("trailing_edge", "Trailing edge", "The orange line is the wake cut, where the upper and lower halves of the mesh join."),
    ("trailing_edge_close", "Trailing edge, closer", "NASA's measured shape closes abruptly over the last 0.06% of the chord. The mesh follows it with one cell or less."),
    ("wall", "First layers above the surface", "Height is strongly stretched in this picture. The first four layers are equal, then each is up to 8% taller."),
    ("domain", "Whole domain", "The outer edge is at least 100 chords from the airfoil."),
    ("quality_angle", "Cell angles", "90 degrees is ideal. The dashed lines are the limits in the plan."),
    ("quality_growth", "Growth between neighbouring layers", "The limit in the plan is 1.2."),
    ("other_layout/layout", "Second layout, for the multi-block test", "Three blocks instead of one. A ring of cells wraps the inner region and closes behind it, across the wake. This figure and the next show the medium mesh."),
    ("other_layout/rear_corner", "Second layout, rear corner", "Three blocks meet at this point instead of four, which no cut of the first mesh can give."),
]
body = ""
for f, t, c in figs:
    svg = re.sub(r"^<\?xml.*?\?>", "", open(D + f + ".svg").read()).strip()
    svg = svg.replace("View shock<", "Shock region<").replace("View trailing_edge_close<", "Trailing edge, closer<")
    svg = svg.replace("View layout<", "Blocks around the airfoil<").replace("View rear_corner<", "Where three blocks meet<")
    body += "<section><h2>%s</h2><p>%s</p>%s</section>" % (t, c, svg)
open(D + "index.html", "w").write("""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>RAE 2822 mesh</title><style>:root{color-scheme:light}body{font:16px/1.5 -apple-system,sans-serif;color:#1a1a1a;background:#fff;max-width:960px;margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0 0 8px}h2{font-size:19px;margin:40px 0 4px}p{margin:0 0 12px}svg{width:100%%;height:auto;display:block}
.t{overflow-x:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:6px 16px 6px 0;border-bottom:1px solid #ddd;white-space:nowrap}</style>
<h1>RAE 2822 mesh, stage 2</h1><p>One block wrapped around the airfoil in a C shape. The surface is the measured section published by NASA. The figures show the fine mesh. No flow has been computed on these meshes for this page.</p>
<div class="t"><table><tr><th>Size</th><th>Cells</th><th>First cell, millionths of chord</th><th>Largest growth near wall</th><th>Smallest angle</th><th>Quality check</th></tr>%s</table></div>%s</html>""" % (rows, body))
