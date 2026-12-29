"""Render saved grid-transfer comparisons. This module never advances either grid."""
import json
from pathlib import Path

import numpy as np

from refinement_study import heave_comparison, write


def history(path):
    a = np.genfromtxt(path, delimiter=",", names=True)
    if not len(a) or not all(np.isfinite(a[k]).all() for k in a.dtype.names):
        raise ValueError(f"empty or non-finite table at {path}")
    return a


def collect(root):
    root = Path(root)
    names = [case+str(n) for case in ("pulse", "vortex", "corner", "shear", "wake") for n in (1, 2)]
    names += ["heave-uniform", "heave-refined", "noise"]
    names += ["gust-radiation-16", "gust-radiation-32", "gust-radiation-64",
              "gust-radiation-16-3d", "gust-open-16"]
    data = {}
    signature = None
    for name in names:
        report = json.loads((root/name/"summary.json").read_text())
        if signature is None:
            signature = report["sha256"]
        if signature != report["sha256"] or name != report["case"]:
            raise ValueError(f"mixed builds or mislabeled data at {name}")
        data[name] = report["results"]
    summary = dict(sha256=signature, pulse=[], resolution=[], sgs=[], wake=[], gust=[])
    for n in (1, 2):
        for direction, item in data["pulse"+str(n)].items():
            summary["pulse"].append(dict(scale=n, direction=direction,
                **{k: item[k] for k in ("reflected_fraction", "transmitted_peak_change",
                                        "transmitted_relative_l2", "delay_s")}))
        for case in ("vortex", "corner"):
            a = data[case+str(n)]
            summary["resolution"].append(dict(scale=n, case=case,
                velocity=a["relative_l2_velocity"], pressure=a["relative_l2_pressure"]))
        a = data["shear"+str(n)]
        summary["resolution"].append(dict(scale=n, case="shear",
            **{k: a[k]["analytic_relative_l2"] for k in ("uniform", "refined")}))
        for t in (64, 1024):
            s = a["sgs_"+str(t)]
            summary["sgs"].append(dict(scale=n, elapsed_s=t, fine=s["fine_model_relative_l2"],
                                       coarse=s["coarse_model_relative_l2"]))
        for s in data["wake"+str(n)]:
            summary["wake"].append(dict(scale=n, sigma_m=s["width_m"], offset_m=s["offset_m"],
                                        peak=s["peak_cp"], centre=s["centre_peak_cp"],
                                        velocity_error=s["relative_l2_velocity"]))
    summary["noise"] = [dict(mean=a["options"]["velocity"],
                             initial=a["samples"][0]["peak_speed_delta"],
                             final=a["samples"][-1]["peak_speed_delta"])
                        for a in data["noise"]]
    for name in names:
        if not name.startswith("gust-"):
            continue
        d = data[name]
        r = d["response"]
        station, = [v for v in r if v["chords"] == 1.5]
        summary["gust"].append(dict(
            case=name, tail_y=d["refined"]["peak_tail_y_m_s"],
            amplitude=max(abs(v["amplitude_change"]) for v in r),
            phase_deg=max(abs(v["phase_change_deg"]) for v in r),
            station_1p5_amplitude_change=station["amplitude_change"],
            station_1p5_phase_change_deg=station["phase_change_deg"],
            high_m_s=max(v["refined"]["high_peak_m_s"] for v in r),
            pressure_rms_Pa=max(v["pressure_rms_difference_Pa"] for v in r)))
    histories = []
    for name in ("heave-uniform", "heave-refined"):
        cfg = data[name]
        a = history(root/name/"heave.csv")
        np.testing.assert_array_equal(a["step"], np.arange(1, 1999))
        work = cfg["force_scale_N"]*a["fz"]*a["speed_m_s"]*cfg["options"]["dt"]
        np.testing.assert_allclose(work, a["wall_work_J"], atol=2e-15, rtol=5e-12)
        histories.append(a[-666:])
    summary["heave"] = heave_comparison(root)
    # A two-step interface cycle can drive a numerical Nyquist line. At
    # finite record length the line also includes startup and site changes.
    a, b = histories
    for key, field in (("lift", "fz"), ("drag", "fx")):
        delta = b[field]-a[field]
        summary["heave"][key+"_even_minus_odd_difference"] = float(
            np.mean(delta[1::2]-delta[::2]))
        wave = np.fft.rfft(delta)
        wave[np.fft.rfftfreq(len(delta)) < .4] = 0.
        summary["heave"][key+"_relative_high_frequency"] = float(
            np.linalg.norm(np.fft.irfft(wave))/np.linalg.norm(a[field]))

    def scan(d, field):
        if isinstance(d, list):
            for e in d:
                yield from scan(e, field)
        elif isinstance(d, dict):
            for k, e in d.items():
                if k == field:
                    yield abs(e)
                yield from scan(e, field)

    summary["maximum_balance_residuals"] = {
        key: max(scan(data, key)) for key in ("mass_fraction", "impulse_fraction")}
    summary["goals"] = assessment(summary)
    return summary


def assessment(summary):
    """Apply the project comparison goals in REFINEMENT.md to all recorded cases."""
    rows = {(d["case"], d["scale"]): d for d in summary["resolution"]}
    vc, vf = (rows["vortex", i] for i in (1, 2))
    pc, pf = (rows["corner", i]["pressure"] for i in (1, 2))
    motion = summary["heave"]
    return {
        "pulse_reflection": all(r["reflected_fraction"] < .01 for r in summary["pulse"]),
        "pulse_peak": all(abs(r["transmitted_peak_change"]) < .01 for r in summary["pulse"]),
        "shear": rows["shear", 2]["refined"] < .02,
        "vortex_velocity": vf["velocity"] < vc["velocity"] < .05,
        "vortex_pressure": vf["pressure"] < vc["pressure"] < .15,
        "corner_pressure": pf < pc < .10,
        "periodic_balances": max(summary["maximum_balance_residuals"].values()) < 1.e-11,
        "prescribed_lift": motion["lift_relative_l2"] < .05,
        "prescribed_work": bool(motion["work_normalized"] < .05),
    }


def plot(root, summary, out):
    import matplotlib.pyplot as plt
    from matplotlib.ticker import PercentFormatter

    blue, orange, black = "#075985", "#b84414", "#12283a"
    plt.rcParams.update({"font.size": 10, "text.color": black, "axes.labelcolor": black,
                         "xtick.color": black, "ytick.color": black, "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#718597",
                         "svg.fonttype": "none", "svg.hashsalt": "refinement"})
    fig, axes = plt.subplots(2, 3, figsize=(14, 7.3), layout="constrained")
    for ax in axes.flat:
        ax.grid(axis="y", color="#d9e3ec", lw=.7)
        ax.set_axisbelow(True)
    a, b, c, d, e, f = axes.flat
    for n, colour in ((1, blue), (2, orange)):
        for direction, style, label in (("out", "-", "fine to coarse"), ("in", "--", "coarse to fine")):
            q = history(root/f"pulse{n}"/(direction+".csv"))
            v = (q["refined_reflected"]-q["uniform_reflected"])/np.max(q["uniform_incident"])
            a.plot(q["time_s"], v, color=colour, ls=style, lw=1.4, label=f"{n}×   {label}")
    a.set(xlim=(115, 260), xlabel="Elapsed time (s)", ylabel="Reflected / incident signal")
    a.yaxis.set_major_formatter(PercentFormatter(1., decimals=2))
    a.set_ylim(bottom=a.get_ylim()[0]-.35*np.ptp(a.get_ylim()))
    a.legend(frameon=True, edgecolor="none", framealpha=1., fontsize=8,
             ncol=2, loc="lower left")
    for i, colour in enumerate((blue, orange)):
        rows = {s["case"]: s for s in summary["resolution"] if s["scale"] == i+1}
        vals = [rows[k][v] for k in ("vortex", "corner") for v in ("velocity", "pressure")]
        b.bar(np.arange(4)+(i-.5)*.37, vals, width=.34, label=f"{i+1}×", color=colour)
        q = history(root/f"wake{i+1}"/"profile.csv")
        c.plot(q["x_m"], q["peak_1p5m"], color=colour, lw=1.5, label=f"{i+1}×")
    b.yaxis.set_major_formatter(PercentFormatter(1., decimals=0))
    b.set(xticks=range(4), xticklabels=["Vortex\nvelocity", "Vortex\npressure", "Oblique\nvelocity",
                                     "Oblique\npressure"], ylabel="Relative field error")
    b.legend(frameon=False, loc="upper left")
    c.set(ylabel="Max |Δp| / dynamic pressure", xlabel="Streamwise position (m)", xlim=(0, 128))
    c.yaxis.set_major_formatter(PercentFormatter(1., decimals=0))
    c.axvspan(28, 82, color="#bcd4e4", alpha=.28, lw=0)
    c.legend(frameon=False)
    pair = [history(root/("heave-"+key)/"heave.csv")[-666:] for key in ("uniform", "refined")]
    for values, colour, label, style in zip(pair, (blue, orange), ("Uniform fine", "Refined box"),
                                            ("-", "--")):
        t = values["phase"]
        d.plot(t, values["fz"], color=colour, ls=style, label=label, lw=1.5)
        f.plot(t, 1.e3*np.cumsum(values["wall_work_J"]), color=colour, ls=style, label=label, lw=1.5)
    jump = (pair[0]["cover"]+pair[0]["expose"]) > 0
    delta = pair[1]["fz"]-pair[0]["fz"]
    e.plot(t, delta, color=blue, lw=1.1)
    e.scatter(t[jump], delta[jump], s=7, c=orange, zorder=4, label="Site changes")
    for ax in (d, e, f):
        ax.set(xlim=(0., 1.), xlabel="Fraction of final heave period")
        ax.legend(frameon=False, fontsize=9)
    d.set_ylabel("Lift coefficient")
    e.set_ylabel("Refined minus uniform lift")
    f.set_ylabel("Cumulative work on wing (mJ)")
    for ax, title in zip(axes.flat, ("A   Pulse reflection", "B   Velocity and pressure",
                                     "C   Thin Gaussian wake", "D   Wing in heave and gust",
                                     "E   Pointwise lift change", "F   Signed wall work")):
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=10)
    fig.savefig(out/"comparison.png", dpi=160)
    svg = out/"comparison.svg"
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text("".join(line.rstrip()+"\n" for line in svg.read_text().splitlines()))
    plt.close(fig)


def report(root):
    root = Path(root)
    summary = collect(root)
    out = root/"report"
    out.mkdir(exist_ok=True)
    write(out/"summary.json", summary)
    plot(root, summary, out)
    missed = [name for name, passed in summary["goals"].items() if not passed]
    print("Unmet comparison goals", missed)
    print(f"Rendered comparisons in {out}")
