"""Paired accuracy checks and force diagnostics for optional defect weighting.

The physical cases use the original benchmark functions, including their
references, initialization and time scales. Only the stress blend changes.
The optional diagnostic plot requires Matplotlib.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from analytic import sheet
from surface_study import couette
from taylor_green import run as vortex
from wale_modes import ACTIVITY, DT, REF_FORCE, SHAPE, WALE, activation, band


def activation_report(weights, steps):
    """Summarize raw statistics of accepted sites. Each row is one time level."""
    stat = np.asarray(weights, dtype=float)
    if (not len(steps) or stat.shape != (len(steps), len(ACTIVITY)) or not np.isfinite(stat).all()
            or np.any(stat < 0) or np.any(stat[:, 0] <= 0)
            or np.any(stat[:, [0, *range(3, len(ACTIVITY))]] % 1.)
            or np.any(stat[:, 1] > stat[:, 2]) or np.any(stat[:, 2] > 1.)
            or np.any(stat[:, 3] > stat[:, 0]) or np.any(np.diff(stat[:, 3:7]) > 0)):
        raise ValueError("invalid weight history")
    total = stat[:, 0].sum()
    idx = stat[:, 2].argmax()
    return dict(samples=len(steps), site_updates=int(total),
                mean_beta=float(stat[:, 1]@stat[:, 0]/total),
                max_beta=float(stat[idx, 2]), max_step=int(steps[idx]),
                max_site=stat[idx, 7:].astype(int).tolist(),
                fraction_over={k[3:]: float(stat[:, j].sum()/total)
                               for j, k in enumerate(ACTIVITY[3:7], 3)})


def observe(out, name, run_case, hrr):
    """A benchmark owns its Flow. The observer receives only accepted states."""
    if hrr is None:
        return run_case(None)
    rows = []
    with (out/(name+"-activation.csv")).open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["step", "time"]+ACTIVITY)

        def record(flow):
            if flow.step != len(rows)+1:
                raise AssertionError("non-consecutive accepted history")
            rows.append(activation(flow))
            writer.writerow([flow.step, flow.time]+rows[-1])

        result = run_case(record)
    if len(rows) != result["steps"]:
        raise AssertionError("incomplete activation history")
    result["activation"] = activation_report(rows, np.arange(1, len(rows)+1))
    return result


def physical(out, cells=32):
    report = {}
    for hrr, label in ((None, "original"), ("defect", "defect")):
        opts = dict(**WALE, hrr=hrr)
        cases = {}
        for n in (24, 48):
            for kernel in ("roma", "linear"):
                name = f"sheet-{kernel}-{n}"

                def run_plane(callback):
                    return sheet(n, marker_kernel=kernel, observe=callback, **opts)

                cases[name] = observe(out, name, run_plane, hrr)
        for n in (4, 8):
            name = f"couette-{n}"

            def run_annulus(callback):
                return couette(n, observe=callback, **opts)

            cases[name] = observe(out, name, run_annulus, hrr)
        name = f"vortex-{cells}"
        directory = out/(name+"-"+label)

        def run_vortex(callback):
            vortex(cells, 1, out=directory, observe=callback, **opts)
            data = json.loads((directory/"summary.json").read_text())
            keys = ("steps", "peak_time", "peak_dissipation", "final_energy",
                    "max_abs_mass_error", "max_mach", "rms_epsilon_error")
            return {k: data[k] for k in keys}

        cases[name] = observe(out, name, run_vortex, hrr)
        report[label] = cases
    return report


def spectrum(v, dt):
    """One-sided, mean-removed power with correct odd/even endpoint weights."""
    x = np.asarray(v)
    f = np.fft.rfftfreq(len(x), dt)
    p = 2.*(abs(np.fft.rfft(x-x.mean()))/len(x))**2
    p[0] *= .5
    if not len(x) % 2:
        p[-1] *= .5
    var = float(p.sum())
    if not np.isclose(var, x.var(), rtol=1.e-12, atol=1.e-22):
        raise ArithmeticError("force power is inconsistent with the time history")
    # The upper edge of the low band is twice U/c = 150 Hz. A low
    # temporal frequency alone cannot establish a physical wake mode.
    high = band(x)
    previous, following = x[:-1], x[1:]
    lag = (float(np.corrcoef(previous, following)[0, 1])
           if previous.std() and following.std() else None)
    return dict(mean=float(x.mean()), rms_fluctuation=np.sqrt(var),
                rms_to_150_Hz=np.sqrt(p[f <= 150.].sum()), rms_over_80pct_nyquist=high,
                high_fraction=high**2/var if var else None, lag_one=lag,
                rms_second_difference_over_4=float(np.sqrt(np.mean((np.diff(x, n=2)/4.)**2))),
                peak_Hz=float(f[p.argmax()]) if var else None)


def trace(path, with_weights):
    """Read a completed 16/c record from this study or the equivalent rigid case."""
    keys = ["step", "time_s", "CD", "CL", "side_N"]+(ACTIVITY if with_weights else [])
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if not set(keys).issubset(reader.fieldnames or []):
            raise ValueError(f"missing force or activity columns in {path}")
        if not with_weights and "mean_beta" in reader.fieldnames:
            raise ValueError("the original force record must have no stress blend")
        data = np.asarray([[float(row[k]) for k in keys] for row in reader], dtype=float)
    if (data.shape != (20000, len(keys)) or not np.isfinite(data).all()
            or not np.array_equal(data[:, 0], np.arange(1, 20001))
            or not np.allclose(data[:, 1], data[:, 0]*DT, rtol=0., atol=1.e-13)):
        raise ValueError("expected 20,000 consecutive 50 μs steps")
    return data


def history(data, with_weights):
    keep = data[:, 0] >= 6000
    post = data[keep]
    result = dict(samples=len(post), start_s=float(post[0, 1]), end_s=float(post[-1, 1]),
                  drag=spectrum(post[:, 2], DT), lift=spectrum(post[:, 3], DT),
                  side=spectrum(post[:, 4]/REF_FORCE, DT))
    # Two disjoint windows expose a transient improvement or late recurrence.
    result["halves"] = []
    for part in np.array_split(post, 2):
        result["halves"].append(dict(first_step=int(part[0, 0]), last_step=int(part[-1, 0]),
                                     drag=spectrum(part[:, 2], DT), lift=spectrum(part[:, 3], DT)))
    if with_weights:
        if not np.all(data[:, 5] == (SHAPE[0]-2)*SHAPE[1]*SHAPE[2]):
            raise ValueError("expected all independent diffuse collision sites")
        result["activation_full"] = activation_report(data[:, 5:], data[:, 0])
        result["activation_post"] = activation_report(post[:, 5:], post[:, 0])
    return result


def records(out, original, defect):
    """Archive raw onset samples and non-overlapping 100-step statistics."""
    if not np.array_equal(original[:, 0], defect[:, 0]):
        raise ValueError("force records do not align")
    with (out/"onset.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["step", "time_s", "CD_original", "CD_defect"])
        for a, b in zip(original, defect):
            if 3830 <= a[0] <= 3910:
                writer.writerow([int(a[0]), a[1], a[2], b[2]])
    with (out/"blocks.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["first_step", "last_step", "end_s", "CD_original", "CD_defect",
                         "alt_original", "alt_defect", "mean_beta", "max_beta",
                         "fraction_over_0.001", "max_step", "max_x", "max_y", "max_z"])
        for i in range(0, len(defect), 100):
            a, b = original[i:i+100], defect[i:i+100]
            info = activation_report(b[:, 5:], b[:, 0])
            alt = [np.sqrt(np.mean((np.diff(q[:, 2], n=2)/4.)**2)) for q in (a, b)]
            writer.writerow([int(b[0, 0]), int(b[-1, 0]), b[-1, 1],
                             a[:, 2].mean(), b[:, 2].mean(), *alt, info["mean_beta"],
                             info["max_beta"], info["fraction_over"]["1e-3"],
                             info["max_step"], *info["max_site"]])


def figure(source, out):
    """Render the archived points directly without a dependency on flow files."""
    from validation_report import BLUE, ORANGE, TEAL, plt, save

    raw, blocks = [np.genfromtxt(source/name, names=True, delimiter=",")
                   for name in ("onset.csv", "blocks.csv")]
    if (not np.array_equal(raw["step"], np.arange(3830, 3911))
            or not np.array_equal(blocks["last_step"], np.arange(100, 20001, 100))):
        raise ValueError("incomplete force records for the figure")
    fig, (onset, alt, weight) = plt.subplots(1, 3, figsize=(13.8, 4.), layout="constrained")
    for ax in (onset, alt, weight):
        ax.grid(axis="y", alpha=.22)
        ax.set_axisbelow(True)
    for key, label, color in (("original", "Original", ORANGE), ("defect", "Defect HRR", TEAL)):
        onset.plot(raw["step"], raw["CD_"+key], lw=1.2 if key == "original" else 2.,
                   label=label, color=color)
        alt.semilogy(blocks["end_s"], blocks["alt_"+key], lw=1.65, label=label, color=color)
    onset.set(title="Fixed foil at onset", xlabel="Accepted step", ylabel="Drag coefficient",
              xticks=np.arange(3830, 3911, 20))
    onset.legend(loc="upper left", fontsize=9)
    alt.set(title="Alternating drag", xlabel="Time (s)", ylabel="RMS of Δ²CD / 4", xlim=(0., 1.))
    weight.semilogy(blocks["end_s"], blocks["max_beta"], color=BLUE, label="Maximum", lw=1.7)
    weight.semilogy(blocks["end_s"], blocks["mean_beta"], color=TEAL, label="Mean", lw=1.7)
    weight.set(title="Activation across fluid sites", xlabel="Time (s)", ylabel="Blend weight β",
               xlim=(0., 1.))
    weight.legend(loc="lower right", fontsize=9)
    save(fig, out/"diagnostic.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="new report folder")
    parser.add_argument("--forces", nargs=2, type=Path, metavar=("ORIGINAL", "DEFECT"),
                        help="compare two completed 20,000-step rigid-foil CSV records")
    parser.add_argument("--cells", choices=(32, 64), type=int,
                        help="Taylor–Green resolution for the physical checks (default 32)")
    parser.add_argument("--plot", action="store_true", help="also draw the force comparison")
    parser.add_argument("--plot-from", type=Path, help="draw only from archived onset and block CSVs")
    args = parser.parse_args()
    if args.plot_from:
        if args.cells or args.forces or args.plot:
            parser.error("--plot-from needs only --out")
        args.out.mkdir(parents=True)
        return figure(args.plot_from, args.out)
    if args.plot and not args.forces:
        parser.error("--plot requires --forces")
    if args.forces and args.cells:
        parser.error("--cells applies only to physical checks")
    if args.forces:
        original, defect = trace(args.forces[0], False), trace(args.forces[1], True)
        result = dict(original=history(original, False), defect=history(defect, True))
        args.out.mkdir(parents=True)
        records(args.out, original, defect)
        if args.plot:
            figure(args.out, args.out)
    else:
        args.out.mkdir(parents=True)
        result = physical(args.out, args.cells or 32)
    path = args.out/"comparison.json"
    path.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(path)


if __name__ == "__main__":
    main()
