#!/usr/bin/env python3
"""schemes.py: shock capturing schemes, turbulence models and the shock-refined M6 mesh side by side.
Reads finished runs only and writes figures/stage3/schemes.html (and its one-file copy). Nothing here changes a stage verdict."""
import csv, glob, html, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import plots, report, stage as S

OUT = os.path.join(S.ROOT, "figures/stage3")
FLOW = os.path.join(OUT, "flow")
ETAS = (0.20, 0.44, 0.65, 0.80, 0.90)
MODEL = {"SA": "SA", "SSTm": "SST"}
LIM = {"van_albada": "van Albada", "koren": "Koren", "weno3": "WENO3", "minmod": "minmod", "none": "none"}
FLUX = {"roe": "Roe", "hllc": "HLLC", "ausm": "AUSM+-up"}


def info(run):
    s = report.load(os.path.join(S.RUNS, run, "status.json"))
    m = "SA with QCR" if s.get("qcr") else "SA" if s["turbulence"] == "SA" else "SST, a1 = %g" % round(s["sst_a1"], 3)
    return m, FLUX[s.get("flux", "roe")], LIM[s["limiter"] if isinstance(s["limiter"], str) else "van_albada"]


def table(head, rows):
    return '<div class="scroll"><table><tr>%s</tr>%s</table></div>' % ("".join("<th>%s</th>" % html.escape(h) for h in head),
        "".join("<tr>%s</tr>" % "".join('<td class="n">%s</td>' % html.escape(c) for c in r) for r in rows))


def figure(name, text):
    return '<figure><img src="flow/%s" alt="%s"><figcaption>%s</figcaption></figure>' % (name, html.escape(text), html.escape(text))


def finished(pattern):
    runs = [os.path.relpath(d, S.RUNS) for d in sorted(glob.glob(os.path.join(S.RUNS, pattern)))]
    return [r for r in runs if S.load(r)]


def tube():
    f = os.path.join(S.ROOT, "solver/build/shock_tube.csv")
    text = subprocess.run([os.path.join(S.ROOT, "solver/bin/test_shock"), f], capture_output=True, text=True, check=True).stdout
    D = list(csv.DictReader(open(f)))
    take = lambda k: [(float(r["x"]), float(r[k])) for r in D if 0.6 <= float(r["x"]) <= 0.95]
    plots.line_chart(os.path.join(FLOW, "schemes_tube.svg"), "Shock tube: density at the contact and the shock", "x / tube length", "Density (dimensionless)",
                     [("exact", take("exact")), ("no limiter", take("roe/none")), ("minmod", take("roe/minmod")), ("van Albada", take("roe/van_albada")), ("WENO3", take("roe/weno3"))],
                     subtitle="Sod's problem, 200 cells, Roe flux")
    rows = [l.split() for l in text.splitlines()[2:-1]]
    return table(["Flux", "Limiter", "Mean error", "Overshoot", "Shock off by"], [[FLUX[r[0]], LIM[r[1]], r[2], r[4], r[5] + " cells"] for r in rows])


def rae():
    exp = S.data("rae2822/cp_experiment.csv")
    E = {n: sorted((r["x"], r["cp"]) for r in exp if r["surface"] == n) for n in ("upper", "lower")}
    m, rows = S.steepest(E["upper"]), []
    for r in finished("rae2822/fine/*"):
        s = S.load(r); x = S.steepest(S.surface(r)["upper"])
        rows.append([*info(r), "%.4f" % s["cl"], "%.5f" % s["cd"], "%.3f" % x, "%+.3f" % (x - m), s["status"]])
    pick = [("SST, a1 = 0.31", "gpu"), ("SST, a1 = 0.355", "gpu_a355"), ("SA", "sa_roe_albada")]
    plots.line_chart(os.path.join(FLOW, "schemes_rae.svg"), "RAE 2822: upper side near the shock, three turbulence models", "x / chord", "Pressure coefficient Cp (dimensionless, negative up)",
                     [(n, [p for p in S.surface("rae2822/fine/" + r)["upper"] if 0.35 <= p[0] <= 0.75]) for n, r in pick],
                     [("wind tunnel, Cook and others", [p for p in E["upper"] if 0.35 <= p[0] <= 0.75])], subtitle="Mach 0.729, 2.31 degrees, fine mesh, Roe flux, van Albada limiter", flip_y=True)
    return table(["Turbulence", "Flux", "Limiter", "CL", "CD", "Shock x/c", "Off by", "Run"], sorted(rows)), m


def m6():
    import m6_shock as M
    y = [e * S.SPAN for e in ETAS]
    runs = [("onera_m6/%s" % l, r) for l in ("medium", "fine") for r in finished("onera_m6/%s/gpu_a355" % l)]
    runs += [("onera_m6_shock/%s" % l, r) for l in ("medium", "fine") for r in finished("onera_m6_shock/%s/*" % l)]
    cut = {r: S.wing_sections(r, os.path.join(S.ROOT, "grids", g), y) for g, r in runs}
    mid = [S.steepest(M.E[e]["upper"], 0.25) for e in ETAS]
    line = lambda x: ["%.3f (%+.3f)" % (a, a - b) for a, b in zip(x, mid)]
    rows = [["wind tunnel", "", "", ""] + ["%.3f" % v for v in mid] + [""],
            ["NASA CFL3D, 69 million", "SA", "", ""] + line([S.steepest(M.nasa(e)["upper"], 0.25) for e in ETAS]) + [""]]
    for g, r in runs:
        rows.append([("shock mesh, " if "shock" in g else "old mesh, ") + g.split("/")[1], *info(r)] + line([S.steepest(cut[r][e * S.SPAN]["upper"], 0.25) for e in ETAS]) + [S.load(r)["status"]])
    best = "fine" if finished("onera_m6_shock/fine/s*") else "medium"
    figs = []
    for e in (0.20, 0.80):
        L = [("old mesh, SST", "onera_m6/%s/gpu_a355" % best), ("shock mesh, SST", "onera_m6_shock/%s/sst355_roe_albada" % best), ("shock mesh, SA", "onera_m6_shock/%s/sa_roe_weno" % best)]
        name = "schemes_m6_%02d.svg" % round(100 * e)
        plots.line_chart(os.path.join(FLOW, name), "ONERA M6: upper side at %d%% of the half span" % round(100 * e), "x / local chord", "Pressure coefficient Cp (dimensionless, negative up)",
                         [(n, cut[r][e * S.SPAN]["upper"]) for n, r in L if r in cut] + [("NASA CFL3D, SA", M.nasa(e)["upper"])],
                         [("wind tunnel, Schmitt and Charpin", M.E[e]["upper"])], subtitle="Mach 0.84, 3.06 degrees, %s mesh" % best, flip_y=True)
        figs.append(figure(name, "Pressure on the upper side at %d%% of the half span. The steep drop toward the tail is the main shock." % round(100 * e)))
    return table(["Mesh", "Turbulence", "Flux", "Limiter"] + ["%d%% span" % round(100 * e) for e in ETAS] + ["Run"], rows), "".join(figs), best


if __name__ == "__main__":
    t = tube(); (r, m) = rae(); (w, figs, best) = m6()
    page = os.path.join(OUT, "schemes.html")
    title = "Shock position: mesh, scheme or turbulence model?"
    open(page, "w").write('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">'
        "<title>%s</title><style>%s</style></head><body><main><h1>%s</h1>" % (title, report.CSS, title)
        + "<p>Three causes were suspected for the shock miss on the ONERA M6 wing: the mesh, the discretization scheme and the turbulence model. Each was changed on its own. "
          "A shock position is the place of the steepest pressure rise. No limit was changed.</p>"
          "<p><b>Answer:</b> the mesh was the main cause on the M6 wing. With cells fitted to the shock, the miss at 80% span fell from 0.096 to 0.014 chord on the fine mesh. "
          "Schemes and turbulence models moved the M6 shock by about one cell. The turbulence model matters more on the RAE 2822 section, where SST with a1 = 0.31 puts the shock too far forward.</p>"
          "<p><b>Still a miss:</b> at 20% span the M6 shock is 0.051 (SA) to 0.055 (SST) chord behind the wind tunnel, above the limit of 0.04, so the stage 3 shock check does not pass at that station. "
          "NASA's CFL3D result with SA on 69 million cells is 0.062 behind at the same place. The reason is not known. Lift and drag on the fine mesh stay within the stage 3 limits.</p>"
        + "<h2>Can the schemes capture a shock?</h2><p>A tube with a known exact answer. Without a limiter the density overshoots. Every limiter removes that and keeps the shock within half a cell.</p>" + figure("schemes_tube.svg", "Density in the shock tube beside the exact answer.") + t
        + "<h2>RAE 2822 wing section: the turbulence model matters</h2><p>Measured shock at x/c = %.3f; the measuring points are 0.025 apart. Differences between schemes are about one mesh cell. The measured pressure rises over several points, "
          "from about 0.525 to 0.6, so the true shock may lie a little further aft than this number; the small lead of SA over SST with a1 = 0.355 is within that doubt.</p>" % m + figure("schemes_rae.svg", "Pressure near the shock with three turbulence models.") + r
        + "<h2>ONERA M6 wing: the mesh matters</h2><p>Shock position x / local chord at five stations, with the distance to the wind tunnel in brackets. The limit of stage 3 is 0.04. At 80%% span the wing has two shocks close together: the old mesh smears them into one slope, the shock mesh shows the rear one. Figures show the %s mesh.</p>" % best + w + figs + "</main></body></html>")
    print(page, report.single_file(page, "schemes_report.html"))
