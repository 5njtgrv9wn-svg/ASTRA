#!/usr/bin/python3
"""Builds figures/stage<N>/index.html.

  report.py --stage 0 --checks checks.json [--run RUN_DIR[=GRID_DIR] ...] [--out DIR] [--list]

checks.json is a list of
  {"id": "plate_cf", "name": "...", "limit": "...", "value": 0.00267, "status": "pass",
   "min": 0.0026, "max": 0.0027, "note": "..."}
- status is "pass", "fail" or "not run". min and max are optional; when given, the value is judged here.
- `--list` prints the ids PLAN.md section 9 requires for the stage. A required check that is absent from the
  file appears as "not run". Extra checks are welcome and are shown after the required ones.

A result is shown as passed only if there is a value, the value is inside min/max when these are given,
and the file says "pass" (or gives no status but does give min or max). Everything else is failed or not run.
"""
import argparse, json, math, os, re, sys, time
from html import escape
from urllib.parse import quote, unquote

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))

TITLES = {"0": "Stage 0: does the solver solve its equations correctly?",
          "1": "Stage 1: NACA 0012 wing section at low speed",
          "2a": "Stage 2a: RAE 2822 wing section near the speed of sound",
          "2b": "Stage 2b: the same wing section with the mesh cut into blocks",
          "3": "Stage 3: ONERA M6 wing near the speed of sound",
          "4a": "Stage 4a: transport airplane, wing and body",
          "4b": "Stage 4b: transport airplane with tail"}

INTRO = {"0": "Before any wing is computed, the solver is tried on problems whose answers are known: still, even flow; "
              "a made-up flow with an exact answer; and a flat plate that NASA has computed with its own codes.",
         "1": "A symmetric wing section in slow air at three angles. NASA has both computed and measured values.",
         "2a": "A wing section fast enough for a shock wave to form on its upper side. The position of the shock is the hard part.",
         "2b": "Large meshes must be cut into blocks. This stage shows that cutting does not change the answer.",
         "3": "The first three-dimensional wing, with two shock waves that merge toward the tip.",
         "4a": "A NASA research airplane similar to a wide-body airliner, at cruise speed and fixed lift.",
         "4b": "The same airplane with its horizontal tail."}

EVERY = [("residual_drop", "The equations are solved far enough", "Imbalance down by at least 4 powers of ten, or flat at the limit of single precision with steady forces"),
         ("forces_steady", "Lift and drag have settled", "Over the last 1,000 iterations: CL changes by less than 0.001 and CD by less than 0.00005"),
         ("mesh_levels", "Three mesh sizes were run", "Coarse, medium and fine, with the trend shown")]

REQUIRED = {   # wording and limits from PLAN.md section 9
    "0": [("uniform_flow", "Even flow stays even", "No change beyond rounding, on a stretched mesh of several blocks"),
          ("mms_compressible", "Error falls fast enough on finer meshes, compressible equations", "Observed order at least 1.8"),
          ("mms_incompressible", "Error falls fast enough on finer meshes, incompressible equations", "Observed order at least 1.8"),
          ("plate_cf", "Friction on the flat plate at x = 0.97", "Within 2% of NASA's value for the same number of cells"),
          ("precision_plate", "Single and double precision agree, flat plate", "CD differs by less than 0.00005, CL by less than 0.001"),
          ("precision_naca", "Single and double precision agree, NACA 0012", "CD differs by less than 0.00005, CL by less than 0.001"),
          ("cpu_gpu_plate", "CPU and GPU agree, flat plate", "CD differs by less than 0.00005, CL by less than 0.001"),
          ("cpu_gpu_naca", "CPU and GPU agree, NACA 0012", "CD differs by less than 0.00005, CL by less than 0.001")],
    "1": [("comp_cl_0", "Compressible solver, 0 degrees: lift", "CL between -0.001 and 0.001"),
          ("comp_cd_0", "Compressible solver, 0 degrees: drag", "CD within 5% of 0.00809"),
          ("comp_cl_10", "Compressible solver, 10 degrees: lift", "CL within 2% of 1.0778"),
          ("comp_cd_10", "Compressible solver, 10 degrees: drag", "CD within 5% of 0.01236"),
          ("comp_cl_15", "Compressible solver, 15 degrees: lift", "CL within 3% of 1.5068"),
          ("comp_cd_15", "Compressible solver, 15 degrees: drag", "CD within 8% of 0.02219"),
          ("inc_cl_10", "Incompressible solver, 10 degrees: lift", "CL within 3% of 1.066"),
          ("inc_cd_10", "Incompressible solver, 10 degrees: drag", "CD within 6% of 0.01236")],
    "2a": [("cl", "Lift", "CL within 0.03 of 0.743"),
           ("shock", "Position of the shock wave", "Within 0.03 chord of the measured position"),
           ("cp_rms", "Pressure along the surface, away from the shock", "Typical (RMS) error below 0.08"),
           ("cd_reported", "Drag reported beside NASA's WIND result", "Stated next to 0.0121; no limit")],
    "2b": [("split_cl", "Same mesh cut into blocks: lift", "CL differs by less than 0.0005"),
           ("split_cd", "Same mesh cut into blocks: drag", "CD differs by less than 0.00002"),
           ("no_step", "No visible step where blocks meet", "Judged from the figures by a person"),
           ("layout_cl", "Different block layout: lift", "CL within 2% of stage 2a"),
           ("layout_cd", "Different block layout: drag", "CD within 5% of stage 2a")],
    "3": [("cl", "Lift", "CL within 5% of 0.269"),
          ("cd", "Drag", "CD within 8% of 0.0170"),
          ("shock", "Position of the shock wave", "Within 0.04 chord at stations 0.20 to 0.90"),
          ("two_shocks", "Two shocks inboard, merging toward the tip", "Judged from the figures by a person")],
    "4a": [("cl", "Lift held at the target", "CL 0.500, plus or minus 0.001"),
           ("cd", "Drag", "CD between 0.0240 and 0.0270"),
           ("alpha", "Angle of attack", "Between 1.95 and 2.50 degrees"),
           ("cm", "Pitching moment", "CM between -0.130 and -0.095"),
           ("cd_trend", "Drag falls smoothly as the mesh is refined", "Each finer mesh gives less drag")],
    "4b": [("cl", "Lift held at the target", "CL 0.500, plus or minus 0.001"),
           ("quality", "Mesh quality", "All mesh checks passed"),
           ("tail_loads", "Tail loads and change from stage 4a reported", "Values stated; no accuracy claim")]}


def is_number(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def judge(c):
    """-> ("pass" | "fail" | "not run", reason for a changed verdict)"""
    said = str(c.get("status") or "").strip().lower().replace("_", " ")
    v = c.get("value")
    lo, hi = c.get("min"), c.get("max")
    if v is None or v == "" or v == [] or v == {}:
        if said in ("fail", "failed"):
            return "fail", "No value was given."
        return "not run", "Marked as passed but no result was given, so it does not count." if said.startswith("pass") else ""
    if is_number(v) and not math.isfinite(v):
        return "fail", "The result is not a number."
    if said == "not run":
        return "not run", ""
    if said in ("fail", "failed"):
        return "fail", ""
    if said not in ("", "pass", "passed"):
        return "not run", "Unknown status '%s'." % c.get("status")
    if lo is not None or hi is not None:
        if not all(is_number(b) and math.isfinite(b) for b in (lo, hi) if b is not None):
            return "not run", "The limits are not numbers."
        if not is_number(v):
            return "not run", "The result is not a number, so it cannot be compared with the limit."
        if (lo is not None and v < lo) or (hi is not None and v > hi):
            return "fail", "Outside the limit" + (", although it was marked as passed." if said else ".")
        return "pass", ""
    return ("pass", "") if said else ("not run", "No verdict was given.")


def merge_checks(stage, given):
    """Required checks first, in the order of PLAN.md; then the extra ones."""
    if not isinstance(given, list) or not all(isinstance(c, dict) for c in given):
        raise ValueError("the checks file must hold a list of objects")
    by_id = {}
    for c in given:
        i = c.get("id") or c.get("name")
        if not i:
            raise ValueError("a check has neither id nor name")
        if i in by_id:
            raise ValueError("check '%s' appears twice" % i)
        by_id[i] = c
    rows = []
    for i, name, limit in REQUIRED[stage] + EVERY:
        c = dict(by_id.pop(i, {}))
        c["name"], c["limit"] = name, limit            # the wording is fixed here, results cannot move a limit
        rows.append(c)
    rows += [dict(c, extra=True) for c in by_id.values()]
    out = []
    for c in rows:
        s, why = judge(c)
        out.append({"name": str(c.get("name") or c.get("id")), "limit": str(c.get("limit") or "none stated"), "status": s,
                    "value": c.get("value"), "note": " ".join(t for t in (why, str(c.get("note") or "")) if t),
                    "extra": bool(c.get("extra"))})
    return out


def verdict(rows):
    n = {s: sum(r["status"] == s for r in rows) for s in ("pass", "fail", "not run")}
    if n["fail"]:
        return "fail", "Not passed: %d of %d checks failed%s." % (n["fail"], len(rows), ", %d not run" % n["not run"] if n["not run"] else "")
    if n["not run"] or not rows:
        return "not run", "Not finished: %d of %d checks have no result yet." % (n["not run"], len(rows))
    return "pass", "Passed: all %d checks are inside their limits." % len(rows)


def show(v):
    if v is None or v == "":
        return "no result"
    if is_number(v):
        if isinstance(v, int) or not math.isfinite(v):
            return str(v)
        return "%.4g" % v if abs(v) < 1e-4 or abs(v) >= 1e6 else ("%.6f" % v).rstrip("0").rstrip(".")
    return str(v)


def load(path):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return None


RUN_WORDS = {"converged": "finished, settled", "stalled": "stopped before it settled", "diverged": "failed (blew up)",
             "running": "still running or interrupted"}


def run_row(run):
    st, fo = load(os.path.join(run, "status.json")), load(os.path.join(run, "forces.json"))
    st = st if isinstance(st, dict) else {}
    fo = fo if isinstance(fo, dict) else {}
    total = fo.get("total") if isinstance(fo.get("total"), dict) else fo
    word = st.get("status") or st.get("state") or next((k for k in RUN_WORDS if st.get(k) is True), None)
    pick = lambda d, *names: next((d[n] for n in names if d.get(n) is not None), None)
    usable = word in ("converged", "stalled")
    return [os.path.relpath(run, ROOT), RUN_WORDS.get(word, str(word) if word else "no status file"),
            pick(st, "equations"), pick(st, "device"), pick(st, "precision"), pick(st, "iterations", "iter"),
            pick(st, "time_seconds"),
            pick(total, "cl") if usable else None, pick(total, "cd") if usable else None, pick(st, "commit")]


CSS = """
:root{--ink:#191919;--soft:#5c5c5c;--line:#dedede;--bg:#fff}
body{font:16px/1.55 -apple-system,"Helvetica Neue",Arial,sans-serif;color:var(--ink);background:var(--bg);margin:0}
main{max-width:1040px;margin:0 auto;padding:32px 24px 64px}
h1{font-size:28px;line-height:1.25;margin:0 0 8px}h2{font-size:21px;margin:44px 0 10px}
p{max-width:70ch}.soft{color:var(--soft)}
.verdict{border:1px solid var(--line);padding:14px 18px;margin:20px 0;font-size:18px;font-weight:600}
.scroll{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:15px}
th,td{text-align:left;vertical-align:top;padding:8px 12px 8px 0;border-bottom:1px solid var(--line)}
th{color:var(--soft);font-weight:500}td.n{font-variant-numeric:tabular-nums;white-space:nowrap}
.s{white-space:nowrap;font-weight:600}.pass{color:#006c10}.fail{color:#b00020}.notrun{color:#5c5c5c}
figure{margin:20px 0 32px}figure img{max-width:100%;height:auto;border:1px solid var(--line)}
figcaption{max-width:70ch;color:var(--soft);font-size:15px;margin-top:6px}
"""
MARK = {"pass": ("pass", "\u2713 Passed"), "fail": ("fail", "\u2717 Failed"), "not run": ("notrun", "\u2013 Not run")}


def status_cell(s):
    return '<span class="s %s">%s</span>' % MARK[s]


def figures_in(folder, sub, captions):
    """Images of figures/stage<N>/<sub>, with captions from <sub>/captions.json ({file: text}) if there."""
    path = os.path.join(folder, sub)
    if not os.path.isdir(path):
        return []
    known = load(os.path.join(path, "captions.json"))
    known = dict(known if isinstance(known, dict) else {}, **captions)
    out = []
    for base, dirs, files in os.walk(path):
        dirs.sort()
        for f in sorted(files):
            if f.lower().endswith((".svg", ".png", ".jpg", ".jpeg")):
                rel = os.path.relpath(os.path.join(base, f), path)
                text = known.get(rel) or known.get(f) or re.sub(r"[_-]+", " ", os.path.splitext(f)[0]).capitalize()
                out.append((sub + "/" + rel, str(text)))
    return out


def build(stage, checks, runs, out, captions=()):
    """runs: list of (run folder, grid folder; None: no flow maps; "": table row only). Returns the path of the page."""
    import plots
    rows = merge_checks(stage, checks)
    state, sentence = verdict(rows)
    os.makedirs(out, exist_ok=True)
    captions, problems = dict(captions), []
    for run, grid in runs:
        if grid == "":
            continue
        name = os.path.relpath(run, os.path.join(ROOT, "runs"))
        name = os.path.basename(run) if name.startswith("..") else name
        prefix = re.sub(r"[^A-Za-z0-9]+", "_", name) + "_"
        made, bad = plots.plot_run(run, os.path.join(out, "flow"), grid, prefix, name)
        captions.update({os.path.basename(f): "%s (%s)" % (t, name) for f, t in made})
        problems += ["%s: %s" % (name, b) for b in bad]

    h = ['<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
         "<title>%s</title><style>%s</style></head><body><main>" % (escape(TITLES[stage]), CSS),
         "<h1>%s</h1><p>%s</p>" % (escape(TITLES[stage]), escape(INTRO[stage])),
         '<div class="verdict">%s &nbsp; %s</div>' % (status_cell(state), escape(sentence)),
         '<p class="soft">The limits were fixed before any result existed (PLAN.md, section 9). '
         "&ldquo;Not run&rdquo; means there is no result; it never counts as passed.</p>",
         "<h2>Checks</h2>"]
    def table(part):
        h.append('<div class="scroll"><table><tr><th>Check</th><th>Limit</th><th>Result</th><th>Verdict</th></tr>')
        for r in part:
            note = '<br><span class="soft">%s</span>' % escape(r["note"]) if r["note"] else ""
            h.append('<tr><td>%s%s</td><td>%s</td><td class="n">%s</td><td>%s</td></tr>'
                     % (escape(r["name"]), note, escape(r["limit"]), escape(show(r["value"])), status_cell(r["status"])))
        h.append("</table></div>")
    table([r for r in rows if not r["extra"]])
    if any(r["extra"] for r in rows):
        h.append("<h3>Additional checks</h3>")
        table([r for r in rows if r["extra"]])
    h.append("<h2>Calculations</h2>")
    if runs:
        h.append('<div class="scroll"><table><tr>' + "".join("<th>%s</th>" % t for t in
                 ("Folder", "State", "Equations", "Device", "Precision", "Iterations", "Seconds", "Lift CL", "Drag CD", "Code version")) + "</tr>")
        for run, _ in runs:
            h.append("<tr>" + "".join('<td class="n">%s</td>' % escape("\u2013" if v is None else show(v)) for v in run_row(run)) + "</tr>")
        h.append("</table></div>")
        h.append('<p class="soft">CL and CD are lift and drag divided by air density, speed squared and wing size, so that different '
                 "sizes and speeds can be compared. They are left out for runs that did not finish.</p>")
    else:
        h.append("<p>No calculation has been included yet.</p>")
    if problems:
        h.append("<h3>Figures that could not be drawn</h3><ul>" + "".join("<li>%s</li>" % escape(p) for p in problems) + "</ul>")
    for sub, title in (("model", "Shape"), ("mesh", "Mesh"), ("flow", "Flow")):
        figs = figures_in(out, sub, captions)
        if figs:
            h.append("<h2>%s</h2>" % title)
        for src, text in figs:
            h.append('<figure><img src="%s" alt="%s"><figcaption>%s</figcaption></figure>' % (quote(src), escape(text, True), escape(text)))
    h.append('<p class="soft">Page made %s by solver/tools/report.py.</p></main></body></html>\n' % time.strftime("%d %B %Y, %H:%M"))
    page = os.path.join(out, "index.html")
    with open(page, "w", encoding="utf-8") as f:
        f.write("\n".join(h))
    return page


def single_file(page, name="stage_report.html"):
    """Writes <page folder>/<name> with every figure inside the file, for sending."""
    import base64
    folder = os.path.dirname(page)
    kinds = {".svg": "image/svg+xml", ".png": "image/png"}
    def put(m):
        with open(os.path.join(folder, unquote(m.group(1))), "rb") as f:
            return 'src="data:%s;base64,%s"' % (kinds[os.path.splitext(m.group(1))[1]], base64.b64encode(f.read()).decode())
    with open(page, encoding="utf-8") as f:
        text = re.sub(r'src="([^":]+\.(?:svg|png))"', put, f.read())
    path = os.path.join(folder, name)
    with open(path, "w", encoding="utf-8") as f:
        f.write(text)
    return path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", required=True, choices=sorted(TITLES))
    ap.add_argument("--checks", help="JSON list; without it every check is shown as not run")
    ap.add_argument("--run", action="append", default=[], metavar="RUN[=GRID]")
    ap.add_argument("--out", help="default figures/stage<N>")
    ap.add_argument("--list", action="store_true", help="print the required checks and stop")
    a = ap.parse_args(argv)
    if a.list:
        for i, name, limit in REQUIRED[a.stage] + EVERY:
            print("%-20s %s | %s" % (i, name, limit))
        return 0
    checks = []
    if a.checks:
        with open(a.checks) as f:
            checks = json.load(f)
    runs = [tuple((r.split("=", 1) + [None])[:2]) for r in a.run]
    page = build(a.stage, checks, runs, a.out or os.path.join(ROOT, "figures", "stage" + a.stage))
    print("wrote", page, "-", verdict(merge_checks(a.stage, checks))[1])
    return 0


if __name__ == "__main__":
    sys.exit(main())
