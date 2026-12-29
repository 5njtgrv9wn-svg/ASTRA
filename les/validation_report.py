"""Audit LES study folders and write compact comparison tables and figures.

Optional dependencies for plotting only: matplotlib, NumPy. The input history and
summary files are read-only. Use a new --out directory for every report.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.patches import Circle

from cylinder import analyze, REFERENCE


INK = "#12283e"
MUTED = "#435a70"
BLUE = "#1d5eac"
TEAL = "#007e77"
ORANGE = "#cb561d"
COLOURS = [ORANGE, BLUE, TEAL, "#8856a7", "#784a29"]
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                      "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": "#b7c5cf",
                      "xtick.color": MUTED, "ytick.color": MUTED, "svg.hashsalt": "ASTRA-LES",
                      "axes.spines.top": False, "axes.spines.right": False,
                      "legend.frameon": False, "axes.titleweight": "bold"})


def check(condition, path):
    if not condition:
        raise ValueError(f"study data inconsistent in {path}")


def table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def load(directory):
    meta = json.loads((directory/"summary.json").read_text())
    data = np.genfromtxt(directory/"history.csv", names=True, delimiter=",", dtype=float)
    check(data["step"][-1] == meta["steps"] and np.allclose(
          data["time"], data["step"]*meta["config"]["dt"], rtol=0., atol=1.e-12), directory)
    return meta, data


def save(fig, path):
    fig.savefig(path, metadata={"Date": None}, dpi=180)
    plt.close(fig)
    # Remove trailing spaces left after path coordinates by the SVG backend.
    path.write_text("\n".join(line.rstrip() for line in path.read_text().splitlines())+"\n")


def outlet_study(directory, out):
    """Trace data for the acoustic comparisons in outlet_study.py."""
    def read(stem):
        return np.genfromtxt(directory/(stem+"_trace.csv"), names=True, delimiter=",")

    pulse, mode, ramp = (read(name) for name in ("pulse", "mode", "ramp"))
    crossing = pulse["step"]/(np.sqrt(3.)*192)
    pref = pulse["reference"]
    envelope = abs(pref).max()
    fig, axes = plt.subplots(2, 2, figsize=(11.2, 6.), layout="constrained")
    impact, echo, ringing, startup = axes.flat
    for name, label, color in (("open", "Fixed pressure", ORANGE), ("radiation", "Radiation", TEAL)):
        style = dict(color=color, label=label, lw=1.8)
        impact.plot(crossing, pulse[name]/envelope, **style)
        ringing.plot(mode["crossings"], mode[name]/.001, **style)
        startup.plot(ramp["crossings"], 100*ramp[name], **style)
    impact.plot(crossing, pref/envelope, color=INK, lw=1.3, ls="--", label="Longer domain")
    echo.plot(crossing, 100*(pulse["radiation"]-pref)/envelope, color=TEAL, lw=1.8)
    startup.axvspan(0., 2.5, color=MUTED, alpha=.1, lw=0.)
    impact.legend(loc="upper right", fontsize=9)
    for ax, name, ylabel, xmax in (
            (impact, "Incident pulse and reflection", "p / incident peak", 1.55),
            (echo, "Echo with the radiation outlet", "Pressure error (% of peak)", 1.55),
            (ringing, "Quarter-wave decay", "Density change / amplitude", 16.),
            (startup, "Acceleration from rest", "Density change (%)", 40.)):
        ax.set_title(name, loc="left")
        ax.set_xlim(0., xmax)
        ax.set_xlabel("Acoustic crossings")
        ax.set_ylabel(ylabel)
        ax.grid(axis="y", color="#e3e8ed")
        ax.set_axisbelow(True)
    save(fig, out/"outlet.svg")


def tgv_study(dirs, out):
    t, eps = np.loadtxt(Path(__file__).with_name("reference_tgv.csv"),
                        skiprows=1, delimiter=",", unpack=True)
    t_ref, e_ref = np.loadtxt(Path(__file__).with_name("reference_energy.csv"),
                              skiprows=1, delimiter=",", unpack=True)
    check(np.array_equal(t, t_ref), "reference times")
    summary, time_series, comparisons = [], [], []
    fig = plt.figure(figsize=(11.4, 5.3), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=(.88, 1.3))
    energy_axis, startup, decay = (fig.add_subplot(part) for part in
                                   (grid[0, 0], grid[1, 0], grid[:, 1]))
    for i, (meta, data) in enumerate(sorted(map(load, dirs), key=lambda x: x[0]["config"]["shape"])):
        c = meta["config"]
        cells = c["shape"][0]
        check(c["shape"] == [cells]*3 and c["nu"] == 1./1600 and c["cs"] == .16
              and c["boundary"] == "periodic" and len(data) == 201, dirs)
        time, energy, diss = data["time"], data["kinetic_energy"], data["dissipation"]
        check(np.allclose(np.diff(time), .05) and np.isclose(energy[0], .125), dirs)
        check(np.allclose(diss, -np.gradient(energy, .05, edge_order=2)), dirs)
        sample = np.rint(t/.05).astype(int)
        diff = diss[sample]-eps
        delta = energy[sample]-e_ref
        rms = float(np.sqrt(np.mean(diff[1:]**2)))
        comparisons.extend(dict(cells=cells, time=t[j], reference_energy_integral=e_ref[j],
                                energy=energy[k], energy_difference=delta[j],
                                reference_dissipation=eps[j], dissipation=diss[k],
                                dissipation_difference=diff[j]) for j, k in enumerate(sample))
        check(np.isclose(rms, meta["rms_epsilon_error"]), dirs)
        peak = 1+np.argmax(diss[1:])
        summary.append(dict(cells=cells, steps=meta["steps"], dt=c["dt"], cs=c["cs"],
                            initial_dissipation=diss[0], min_startup_dissipation=min(diss[:11]),
                            peak_time=time[peak], peak_dissipation=diss[peak],
                            rms_error=rms, final_kinetic_energy=energy[-1],
                            final_relative_energy_difference=delta[-1]/e_ref[-1],
                            rms_energy_error=np.sqrt(np.mean(delta[1:]**2)),
                            max_abs_mass_error=np.max(np.abs(data["mass_error"])),
                            max_mach=np.max(data["peak_mach"]),
                            max_mean_nu_sgs=np.max(data["nu_sgs_mean"])))
        for row in data:
            # Missing enstrophy samples are left blank. All other fields are
            # sampled together, including the transient at the first time levels.
            check(all(np.isfinite(row[name]) for name in data.dtype.names
                      if name != "enstrophy"), dirs)
            time_series.append(dict(cells=cells, step=int(row["step"]),
                                    **{name: row[name] if np.isfinite(row[name]) else ""
                                       for name in data.dtype.names if name != "step"}))
        style = dict(color=COLOURS[i % len(COLOURS)], label=f"{cells}³", lw=1.85)
        energy_axis.plot(time, energy, **style)
        startup.plot(time[:11], diss[:11], marker=".", ms=4, **style)
        decay.plot(time[10:], diss[10:], **style)
    decay.scatter(t[1:], eps[1:], s=28, color=INK, marker="o", edgecolor="white", lw=.5,
                  zorder=10, label="768³ spectral reference")
    energy_axis.scatter(t, e_ref, s=21, color=INK, edgecolor="white", lw=.5, zorder=10)
    for ax, name in [(energy_axis, "Kinetic energy"), (startup, "Initial transient"),
                     (decay, "Dissipation rate after startup")]:
        ax.set_title(name, loc="left")
        ax.set_xlabel("Convective time")
        ax.grid(axis="y", color="#e3e8ed", linewidth=.8)
        ax.set_axisbelow(True)
    energy_axis.set(xlim=(-.15, 10.15), ylim=(0., .132), ylabel="Specific energy")
    startup.set(xlim=(-.01, .51), ylabel="Energy decay rate")
    decay.set(xlim=(.45, 10.15), ylabel="Energy decay rate")
    decay.set_xticks([1, 2, 4, 6, 8, 10])
    decay.set_ylim(bottom=min(0., decay.get_ylim()[0]))
    energy_axis.legend(loc="lower left", ncol=len(dirs), handlelength=2., columnspacing=1.35)
    decay.legend(handles=[decay.collections[0]], loc="upper left", fontsize=9.)
    table(out/"tgv_summary.csv", summary)
    table(out/"tgv_comparison.csv", comparisons)
    table(out/"tgv_history.csv", time_series)
    save(fig, out/"tgv.svg")


def wake_study(dirs, out):
    summary, time_series = [], []
    showcase = None
    for directory in dirs:
        meta, data = load(directory)
        c = meta["config"]
        nx, ny, nz = c["shape"]
        h = c["dx"]
        check(c["boundary"] == "open" and c["nu"] == .01 and c["cs"] == 0.
              and c["velocity"] == [1., 0., 0.] and meta["reference_overset_grid"] == REFERENCE
              and np.all(np.diff(data["step"]) == 1), directory)
        t, cd, cl = data["time"], data["cd"], data["cl"]
        window = t>=meta["average_after"]
        wake = analyze(t[window], cd[window], cl[window])
        check("st" in wake and all(np.isclose(v, meta["wake"][k])
                                   for k, v in wake.items() if k != "relative_differences"), directory)
        boundaries = np.genfromtxt(directory/"boundaries.csv", names=True, delimiter=",")
        boundaries = boundaries[boundaries["time"] >= meta["average_after"]]
        difference = np.mean(boundaries["inlet_kg_s"]-boundaries["outlet_kg_s"])/(ny*nz*h*h)
        check(np.isclose(difference, meta["mean_flux_difference"])
              and np.isclose(boundaries["min_outlet_velocity_m_s"].min(), meta["min_outlet_velocity_m_s"])
              and np.isclose(data["slip_rms"][window].mean(), meta["mean_slip_rms"])
              and np.isclose(data["slip_max"][window].max(), meta["worst_slip"]), directory)
        n = int(round(1./h))
        lx, lz = round(h*(nx-1)), round(h*nz)
        key = f"{lx}x{lz}_n{n}"
        summary.append(dict(case=key, cells_per_diameter=n, span_planes=ny, upstream=-c["origin"][0],
                            length=lx, height=lz, mach=meta["mach"], end_time=t[-1], dt=c["dt"],
                            steps=meta["steps"], markers=meta["markers"], peak_end_mach=meta["peak_end_mach"],
                            min_end_density=meta["end_density_range"][0],
                            max_end_density=meta["end_density_range"][1],
                            mean_flux_difference=meta["mean_flux_difference"],
                            min_outlet_velocity_m_s=meta["min_outlet_velocity_m_s"],
                            mean_slip_rms=meta["mean_slip_rms"], worst_slip=meta["worst_slip"],
                            **{k: v for k, v in wake.items() if k != "relative_differences"},
                            **{k+"_rel_difference": v for k, v in wake["relative_differences"].items()}))
        stride = max(1, int(round(.1/c["dt"])))
        time_series.extend(dict(case=key, time=a, cd=d, cl=l)
                           for a, d, l in zip(t[::stride], cd[::stride], cl[::stride]))
        if showcase is None or (lx*lz, n) > showcase[:2]:
            showcase = (lx*lz, n, directory, meta, data)
    table(out/"cylinder_summary.csv", summary)
    table(out/"cylinder_history.csv", time_series)
    _, n, directory, meta, data = showcase
    c = meta["config"]
    nx, _, nz = c["shape"]
    with np.load(directory/"section.npz", allow_pickle=False) as section:
        u = section["velocity"]
    x = c["origin"][0]+np.arange(nx)*c["dx"]
    z = c["origin"][2]+np.arange(nz)*c["dx"]
    # Right-handed x (flow), y (span), z (up). Positive curl along +y.
    curl = np.gradient(u[..., 0], c["dx"], axis=1)-np.gradient(u[..., 2], c["dx"], axis=0)
    keep_x = (x>=-1.5) & (x<=14.)
    keep_z = np.abs(z)<=3.2
    xc, zc = x[keep_x], z[keep_z]
    vorticity = curl[np.ix_(keep_x, keep_z)].T
    fig = plt.figure(figsize=(10.8, 6.4), layout="constrained")
    top, bottom = fig.subplots(2, 1, gridspec_kw={"height_ratios": (2.2, 1.)})
    h = c["dx"]/2
    image = top.imshow(vorticity, origin="lower", vmin=-2., vmax=2., cmap="RdBu_r",
                       interpolation="nearest", extent=(xc[0]-h, xc[-1]+h, zc[0]-h, zc[-1]+h))
    top.add_patch(Circle((0., 0.), .5, facecolor=INK, edgecolor="white", lw=.7))
    lx, lz = round(c["dx"]*(nx-1)), round(c["dx"]*nz)
    top.set_title(f"Spanwise vorticity at t = {data['time'][-1]:g}     ·     "
                  f"{lx}D × {lz}D domain     ·     {n} intervals per diameter", loc="left")
    top.set_ylabel("z / D")
    top.set_xlabel("x / D")
    fig.colorbar(image, ax=top, label="Vorticity × D / U", extend="both", shrink=.82)
    bottom.set_title("Lift during the measurement window", loc="left")
    window = data["time"]>=meta["average_after"]
    bottom.plot(data["time"][window], data["cl"][window], color=TEAL, lw=1.8)
    bottom.set_xlim(meta["average_after"], data["time"][-1])
    bottom.set_xlabel("Convective time")
    bottom.set_ylabel("Lift coefficient")
    bottom.grid(axis="y", color="#e3e8ed")
    save(fig, out/"cylinder.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collision", choices=("regularized", "recursive"), default="regularized",
                        help="require this solver in every supplied study")
    parser.add_argument("--tgv", type=Path, nargs="+")
    parser.add_argument("--cylinder", type=Path, nargs="+")
    parser.add_argument("--outlet", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not args.tgv and not args.cylinder and not args.outlet:
        parser.error("supply at least one Taylor–Green, cylinder or outlet study")
    directories = (args.tgv or [])+(args.cylinder or [])
    if args.outlet:
        directories.append(args.outlet)
    for directory in directories:
        # Studies recorded before the collision option always used second-order projection.
        summary = directory/"summary.json"
        settings = json.loads(summary.read_text())["config"] if summary.is_file() else {}
        if settings.get("collision", "regularized") != args.collision:
            parser.error(f"{directory} does not use --collision {args.collision}")
    args.out.mkdir(parents=True, exist_ok=False)
    if args.tgv:
        tgv_study(args.tgv, args.out)
    if args.cylinder:
        wake_study(args.cylinder, args.out)
    if args.outlet:
        outlet_study(args.outlet, args.out)


if __name__ == "__main__":
    main()
