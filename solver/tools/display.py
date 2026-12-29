#!/usr/bin/env python3
"""display.py: figures/stage4b/display.html, the airplane on the largest mesh this computer can run.
Reads the finished runs in runs/crm_wbt_display/display (SST first, then SA and SA with QCR if they are there)."""
import base64, html, json, os, struct, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plots, report, schemes, separation, stage as S

OUT = os.path.join(S.ROOT, "figures/stage4b")
FLOW = os.path.join(OUT, "flow")
GRID = "crm_wbt_display/display"
SST, SA, QCR = GRID + "/sst355_roe_albada", GRID + "/sa_roe_weno", GRID + "/sa_qcr_roe_weno"
DIV = ("#0d409e", "#66ade6", "#f2f2ed", "#f5996b", "#b30f1a")            # the two ramps of render.cpp
SEQ = ("#1a1a59", "#266ba6", "#40b39e", "#ccd959", "#fa8c26")
MACH_KEY = (SEQ, 0.4, 1.4, "Mach number")
CP_KEY = (DIV, -1, 1, "Pressure coefficient Cp")
GREEN = ("#339e73", "Boundary of the supersonic region")


def picture(name, key, *options, green=False):
    """One picture with its colour scale, as an SVG that carries the PNG inside"""
    tmp = os.path.join(S.ROOT, "solver/build/display.png")
    subprocess.run([os.path.join(S.ROOT, "solver/bin/render"), os.path.join(S.ROOT, "grids", GRID), os.path.join(S.RUNS, SST), tmp, *options], check=True)
    with open(tmp, "rb") as f:
        raw = f.read()
    w, h = struct.unpack(">II", raw[16:24])
    ramp, lo, hi, label = key
    W, H, x = w + 60, h + 130, 30
    font = 'font-family="-apple-system,Helvetica Neue,Arial,sans-serif" font-size="22" fill="#191919"'
    o = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d"><rect width="%d" height="%d" fill="#ffffff"/>' % (W, H, W, H),
         '<defs><linearGradient id="g">%s</linearGradient></defs>' % "".join('<stop offset="%g" stop-color="%s"/>' % (i / 4, c) for i, c in enumerate(ramp)),
         '<image x="30" y="20" width="%d" height="%d" href="data:image/png;base64,%s"/>' % (w, h, base64.b64encode(raw).decode()),
         '<text x="%d" y="%d" %s>%s</text><rect x="%d" y="%d" width="400" height="18" fill="url(#g)"/>' % (x, h + 58, font, label, x, h + 70)]
    for i in range(5):
        o.append('<text x="%g" y="%d" text-anchor="%s" %s>%g</text>' % (x + 100 * i, h + 114, ("start", "middle", "middle", "middle", "end")[i], font, lo + (hi - lo) * i / 4))
    if green:
        o.append('<rect x="%d" y="%d" width="26" height="18" fill="%s" fill-opacity="0.45"/><text x="%d" y="%d" %s>%s</text>' % (x + 470, h + 70, GREEN[0], x + 506, h + 87, font, GREEN[1]))
    with open(os.path.join(FLOW, name), "w") as f:
        f.write("".join(o) + "</svg>")


def root_picture(runs):
    """The wing root from behind and above, one panel for each run; red indicates first-cell flow toward the nose"""
    o, tmp, W, H = [], os.path.join(S.ROOT, "solver/build/display.png"), 1500, 0
    font = 'font-family="-apple-system,Helvetica Neue,Arial,sans-serif" fill="#191919"'
    for name, run in runs:
        subprocess.run([os.path.join(S.ROOT, "solver/bin/render"), os.path.join(S.ROOT, "grids", GRID), os.path.join(S.RUNS, run), tmp, "color=reversed", "half=1",
                        "eye=9.5,3.8,3.2", "at=5.12,0.52,0.55", "fov=5.5", "size=1440,760"], check=True)
        with open(tmp, "rb") as f:
            raw = f.read()
        w, h = struct.unpack(">II", raw[16:24])
        o.append('<text x="30" y="%d" font-size="28" font-weight="600" %s>%s</text><image x="30" y="%d" width="%d" height="%d" href="data:image/png;base64,%s"/>' % (H + 42, font, name, H + 58, w, h, base64.b64encode(raw).decode()))
        o += ['<text x="%d" y="%d" font-size="24" %s>%s</text>' % (x, H + y, font, s) for x, y, s in ((90, 150, "fuselage"), (1080, 560, "wing, upper side"))]
        H += 58 + h + 20
    o.append('<rect x="30" y="%d" width="26" height="18" fill="#d91f1f"/><text x="66" y="%d" font-size="24" %s>Red marks flow toward the nose in the first cells off the wall. View from behind and above.</text>' % (H + 14, H + 31, font))
    with open(os.path.join(FLOW, "display_root.svg"), "w") as f:
        f.write('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d"><rect width="%d" height="%d" fill="#ffffff"/>' % (W, H + 50, W, H + 50) + "".join(o) + "</svg>")


def main():
    os.makedirs(FLOW, exist_ok=True)
    s = S.load(SST)
    if not s or s["status"] != "converged":
        sys.exit("the SST run on the large mesh has not converged")
    more = [(n, r) for n, r in (("SA", SA), ("SA with QCR", QCR)) if os.path.exists(os.path.join(S.RUNS, r, "forces.json")) and S.load(r)["status"] == "converged"]
    sa_note = ("<p>The SA runs, with and without QCR, stopped with steady forces and flat residuals. Their flow residuals fell by more than 4 orders, "
               "but the turbulence residual fell only about 600 times (2.8 orders), so they are less tightly converged than the SST run.</p>")
    picture("display_front.svg", CP_KEY)
    picture("display_bubble.svg", CP_KEY, "bubble=1", green=True)
    picture("display_mach.svg", MACH_KEY, "color=grey", "cuts=0.6,1.1,1.6,2.1,2.6,3.1,3.6", "calm=0.85,0.06", "mach=0.4,1.4", "box=2,8.5,-0.8,2.5")
    picture("display_top.svg", CP_KEY, "eye=5.2,0.001,30", "up=-1,0,0", "at=5.2,0,0", "fov=21", "size=1700,1700")
    picture("display_wing.svg", CP_KEY, "eye=0.5,9,6.5", "at=5.6,1.7,0.6", "fov=26")
    root_picture([(n + ", 14.3 million cells", r) for n, r in [("SST", SST)] + more])
    root = []
    R = [("fine mesh, 4.9 million, SST", "crm_wbt/fine/gpu_a355", "crm_wbt/fine")] + [("this mesh, 14.3 million, " + n, r, GRID) for n, r in [("SST", SST)] + more]
    for n, r, g in R:
        q = separation.wing_root(separation.Grid(os.path.join(S.ROOT, "grids", g)), os.path.join(S.RUNS, r))
        root.append([n] + ["%.1f%%" % (100 * q[k]) for k in ("length", "length_body", "width", "height")] + ["%.3f%%" % (100 * (q["area"] + q["area_body"])), "%.2f" % q["front"], "%.0f%%" % (100 * q["speed"])])
    ys = [0.8, 1.6, 2.4, 3.2]
    cut = {n: S.wing_sections(r, os.path.join(S.ROOT, "grids", g), ys) for n, r, g in R}
    for y in (1.6, 3.2):
        plots.line_chart(os.path.join(FLOW, "display_cp_y%02d.svg" % round(10 * y)), "Pressure along the wing at y = %g reference chords" % y, "x / local chord", "Pressure coefficient Cp (dimensionless, negative up)",
                         [(n, S.around(c[y])) for n, c in cut.items()], subtitle="Mach 0.85, lift 0.500", flip_y=True)
    shock = [[n] + ["%.3f" % S.steepest(c[y]["upper"], 0.25) for y in ys] for n, c in cut.items()]
    trend = [("SST, a1 = 0.355", [(q["cells"], q["cd"]) for q in map(S.load, ["crm_wbt/%s/gpu_a355" % l for l in S.LEVELS] + [SST])])]
    plots.line_chart(os.path.join(FLOW, "display_cd.svg"), "Airplane with tail: drag at lift 0.500", "Number of cells", "Drag coefficient CD (dimensionless)",
                     trend + [(n, [(S.load(r)["cells"], S.load(r)["cd"])]) for n, r in more], xlog=True, dots=True)
    rows = []
    for n, r in [(l + " mesh, SST", "crm_wbt/%s/gpu_a355" % l) for l in S.LEVELS] + [("largest mesh, SST", SST)] + [("largest mesh, " + n, r) for n, r in more]:
        q = S.load(r)
        rows.append([n, "%.2f million" % (q["cells"] / 1e6), "%.4f" % q["cl"], "%.5f" % q["cd"], "%.3f" % q["alpha_deg"], "%.4f" % q["cm"]])
    fine, st = S.load("crm_wbt/fine/gpu_a355"), report.load(os.path.join(S.RUNS, SST, "status.json"))
    fig = lambda n, t: schemes.figure(n, t)
    title = "Transport airplane at Mach 0.85 on %.2f million cells" % (s["cells"] / 1e6)
    h = ('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>%s</title><style>%s</style></head><body><main><h1>%s</h1>' % (title, report.CSS, title)
      + "<p>NASA's Common Research Model with its horizontal tail, in cruise at lift 0.500 and Reynolds number 5 million. This is about the largest mesh this computer can hold (14.9 million cells also ran). "
        "The run converged after %d steps in %.1f hours on the graphics processor. Half of the airplane was computed; the pictures mirror it.</p>" % (st["iterations"], st["time_seconds"] / 3600)
      + "<h2>Pressure and shock waves</h2>"
      + fig("display_front.svg", "Pressure on the airplane. Blue is suction, red is pressure. The dark blue area on the wing ends at the shock wave.")
      + fig("display_bubble.svg", "Inside the green surface the air moves faster than sound. The surface ends sharply at the rear, at the shock. A thin supersonic patch also appears behind the cockpit.")
      + fig("display_mach.svg", "Mach number in seven slices along the wing. The free stream, within 0.06 of Mach 0.85, is left clear.")
      + fig("display_top.svg", "Pressure seen from above. The shock runs along the whole wing.")
      + fig("display_wing.svg", "Wing and body from the front quarter.")
      + "<h2>Separation at the wing root</h2><p>The flow separates in the corner between wing and fuselage, on the upper side at the trailing edge. "
        "A very thin reversed strip starts at about two thirds of the root chord, close to the shock position at the nearest station below, and opens into a small bubble at the trailing edge. Apart from the blunt trailing edge itself, no reversed flow was found on the rest of the wing's upper side.</p>"
      + fig("display_root.svg", "The rear end of the wing root. Red marks reversed axial flow next to the wall.")
      + schemes.table(["Run", "Length on the wing", "Length on the fuselage", "Width on the wing", "Height on the fuselage", "Reversed area, both walls", "Strip starts at x/c", "Strongest reversed speed / flight speed"], root)
      + ("<p>The bubble depends strongly on the turbulence model. With the same mesh and scheme, adding QCR to SA cuts the reversed area from %s to %s. The bubble shrinks most on the wing (width %s to %s) and becomes shorter on the fuselage (%s to %s), "
         "while its height there hardly changes. Its total area is then close to the SST one, though more of it lies on the fuselage. The SST run also uses another limiter (van Albada instead of WENO3), so its difference from the SA runs is not only the model.</p>"
         % (root[2][5], root[3][5], root[2][3], root[3][3], root[2][2], root[3][2]) if len(more) == 2 else "")
      + "<p>Lengths are in percent of the local wing chord at the root. Each length counts the part wider (on the wing) or higher (on the fuselage) than 0.25% of that chord, and changes with this limit. The area is in percent of the root chord squared. "
        "Published computations of this airplane at the same lift show no bubble or a small one here (Park and others, AIAA 2013-0050). They also report that the bubble depends on the turbulence model, the scheme and the mesh, "
        "that QCR, a correction of the turbulence stresses in corners, reduces it, and that the large bubble some codes give at higher angles was not seen in the wind tunnel. So its size here is a prediction, not a validated value. "
        "Small reversed areas also exist in front of the wing root and the tail root, where the flow stops against them, and at the end of the fuselage.</p>"
      + "<h2>Is the mesh fine enough?</h2><p>Drag falls by %.1f%% from the earlier fine mesh to this one, so it still depends on the mesh. The shock moves by at most %.3f chord at the four stations below. "
        "There is no wind tunnel or workshop value for this shape in the project, so the drag has no accuracy verdict.</p>"
        % (S.percent(fine["cd"], s["cd"]) * s["cd"] / fine["cd"], max(abs(float(p) - float(q)) for p, q in zip(shock[0][1:], shock[1][1:])))
      + fig("display_cd.svg", "Drag on four meshes. Each dot is one run. The four meshes are not an even refinement: on the largest one, cells at the wing shock are 2 to 4 times shorter than on the fine mesh.")
      + schemes.table(["Run", "Cells", "CL", "CD", "Angle (degrees)", "CM"], rows)
      + "<h3>Shock position, x / local chord</h3>" + schemes.table(["Run"] + ["y = %g" % y for y in ys], shock)
      + ("<p>QCR moves the shock forward by %.3f chord at the outermost station, and by at most %.3f at the other three.</p>" % (float(shock[2][4]) - float(shock[3][4]), max(float(p) - float(q) for p, q in zip(shock[2][1:4], shock[3][1:4]))) if len(more) == 2 else "")
      + "".join(fig("display_cp_y%02d.svg" % round(10 * y), "Pressure along the wing section at y = %g reference chords. The steep step on the upper side is the shock." % y) for y in (1.6, 3.2))
      + "<h2>Known weak spots</h2>" + (sa_note if more else "") + "<p>At the rear end of the tail tip, neighbouring cells differ by up to 8.9 times in size (10.6 on the earlier fine mesh). It is a very small area.</p></main></body></html>")
    page = os.path.join(OUT, "display.html")
    with open(page, "w") as f:
        f.write(h)
    print(page, report.single_file(page, "display_report.html"))
    for r in rows + shock + root:
        print(r)


if __name__ == "__main__":
    main()
