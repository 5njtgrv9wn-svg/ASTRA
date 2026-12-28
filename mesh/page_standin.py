"""Builds figures/stage4/mesh/standin/index.html (trial wing and body, not the CRM). Run from the project folder."""
import json, re
D = "figures/stage4/mesh/standin/"
rows = ""
for l in ("coarse", "medium", "fine"):
    g = json.load(open("grids/wb_standin/%s/grid.json" % l))
    rows += "<tr><td>%s</td><td>%s</td><td>%.2f</td><td>%s</td></tr>" % (
        l, format(g["cells_total"], ","), g["largest_growth_ratio"], "passed" if g["pass"] else "failed on growth near the wall (limit 1.2)")
figs = [
    ("surface", "Mesh on the surface", "Cells gather at the wing edges and where the wing meets the body. Toward the nose and tail they are still too long. The ends look faceted, partly because only every third line is drawn."),
    ("surface_tip", "Wing tip", "The flat tip is filled by two extra blocks, so no cell is squeezed to a line."),
    ("blocks", "Blocks", "Four blocks: around the wing from body to tip, beyond the tip, and two that fill the tip."),
    ("symmetry_near", "Symmetry plane", "Half the airplane is meshed; this is the plane down its middle."),
    ("quality_angle", "Cell angles", "90 degrees is ideal. The dashed lines are the limits in the plan."),
]
body = "".join("<section><h2>%s</h2><p>%s</p>%s</section>" % (t, c, re.sub(r"^<\?xml.*?\?>", "", open(D + f + ".svg").read()).strip()) for f, t, c in figs)
style = re.search(r"<style>.*?</style>", open("figures/stage1/mesh/index.html").read(), re.S).group(0)
open(D + "index.html", "w").write('<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Trial wing and body mesh</title>'
    + style + "<h1>Trial wing and body mesh</h1><p>This is a made-up shape for testing the mesh generator. It is <b>not</b> NASA's airplane. The figures show the fine mesh, with some lines left out.</p>"
    + '<div class="t"><table><tr><th>Size</th><th>Cells</th><th>Largest growth near wall</th><th>Quality check</th></tr>' + rows + "</table></div>" + body + "</html>")
