"""Builds figures/stage4/mesh/crm_wbt_display/index.html from the SVG figures and grid.json. Run from the project folder."""
import json, re
D = "figures/stage4/mesh/crm_wbt_display/"
g, f = (json.load(open("grids/%s/grid.json" % p)) for p in ("crm_wbt_display/display", "crm_wbt/fine"))
def line(name, *v): return "<tr><td>%s</td>%s</tr>" % (name, "".join("<td>%s</td>" % x for x in v))
rows = (line("Cells", format(f["cells_total"], ","), format(g["cells_total"], ","))
        + line("Cell size at the main shock, share of local wing chord", "0.7 to 1.2%", "0.31 to 0.55%")
        + line("Longest wing cell along the span, in local chords", "0.69", "0.13")
        + line("Longest tail cell along the span, in tail chords", "0.20", "0.08")
        + line("Largest growth between layers near walls (limit 1.2)", "%.3f" % f["largest_growth_ratio"], "%.3f" % g["largest_growth_ratio"])
        + line("Smallest cell angle (limit 10°, near walls 20°)", "%.1f°" % f["smallest_interior_angle_deg"], "%.1f°" % g["smallest_interior_angle_deg"])
        + line("Quality check", *("passed" if x["pass"] else "FAILED" for x in (f, g))))
figs = [
    ("surface", "Airplane surface", "Half of the airplane; the other half is its mirror image. Only every eighth line is drawn."),
    ("wing_shock_display", "Wing from above, largest mesh", "Near the middle of the wing. The dense band follows the shock wave."),
    ("wing_shock_fine", "The same place, earlier fine mesh", "For comparison."),
    ("wing_section_display", "Section above the wing at the shock, largest mesh", "Lines are dense at the wall and in the band around the shock."),
    ("wing_section_fine", "The same section, earlier fine mesh", "For comparison."),
    ("surface_aft_display", "Rear body and tail", "The lines wrap around the tail and spread out over the body."),
    ("tail_root_nose_display", "Front of the tail where it meets the body", "Lines should bend smoothly around the nose."),
    ("tail_tip_nose_display", "Tail tip, front, largest mesh", "Neighbouring rows here now differ by a factor of about 1.2 along the span."),
    ("tail_tip_nose_fine", "The same place, earlier fine mesh", "Here they differed by a factor of 4 to 5."),
    ("tail_tip_edge_display", "Tail tip, rear end", "This is still a weak spot: some neighbouring cells differ by a factor of up to 9."),
    ("symmetry_aft_display", "Section through the middle, behind the body", "Lines should leave the body at right angles and change size smoothly."),
    ("quality_angle", "Cell angles", "90 degrees is ideal. The dashed lines are the limits in the plan."),
    ("quality_growth", "Growth between neighbouring layers", "The limit in the plan is 1.2 near the wall."),
]
body = ""
for n, t, c in figs:
    svg = re.sub(r"^<\?xml.*?\?>", "", open(D + n + ".svg").read()).strip()
    svg = svg.replace(' stroke="#222" stroke-width=".5"/>', "/>").replace('<svg ', '<svg class="m" ', 1) if 'stroke="#222"' in svg else svg
    body += "<section><h2>%s</h2><p>%s</p>%s</section>" % (t, c, svg)
open(D + "index.html", "w").write("""<!DOCTYPE html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Largest airplane mesh</title><style>:root{color-scheme:light}body{font:16px/1.5 -apple-system,sans-serif;color:#1a1a1a;background:#fff;max-width:960px;margin:0 auto;padding:24px 16px}
h1{font-size:26px;margin:0 0 8px}h2{font-size:19px;margin:40px 0 4px}p{margin:0 0 12px}svg{width:100%%;height:auto;display:block}
.m path{stroke:#222;stroke-width:.5}.t{overflow-x:auto}table{border-collapse:collapse;font-variant-numeric:tabular-nums}td,th{text-align:left;padding:6px 16px 6px 0;border-bottom:1px solid #ddd;white-space:nowrap}</style>
<h1>Largest airplane mesh, stage 4</h1><p>Half of NASA's Common Research Model with wing, body and horizontal tail, in 18 blocks. This is about the largest mesh the solver can run on this Mac. No flow has been computed on it yet.</p>
<div class="t"><table><tr><th></th><th>Earlier fine mesh</th><th>Largest mesh</th></tr>%s</table></div>%s</html>""" % (rows, body))
