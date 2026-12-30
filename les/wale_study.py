"""Compare fixed SGS closures on two laminar walls and the periodic 3-D vortex.

Run from the ASTRA root with 'python les/wale_study.py --out runs/wale'.
Uses one lattice worker, NumPy and the reference data shipped with ASTRA.
The optional figure additionally uses Matplotlib.
"""

import argparse
import csv
import importlib.util
import json
import sys
from dataclasses import asdict
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from analytic import sheet
from astra_les import Flow
from surface_study import box, couette
from taylor_green import run, write_table

HERE = Path(__file__).resolve().parent
MODELS = {
    "off": {"cs": 0.},
    "smagorinsky": {"cs": .16},
    "wale": {"sgs": "wale", "cs": 0., "cw": .5},
}
GRIDS = (32, 64)


def legacy(directory, *, pre_hrr=False):
    """Compare identical legacy calls and full checkpoints on the same host.

    Only pass a trusted, separately built checkout. This executes its wrapper
    and native library alongside the current ones.
    """
    path = directory.resolve()/"astra_les.py"
    spec = importlib.util.spec_from_file_location("_astra_before_wale", path)
    old = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = old
    spec.loader.exec_module(old)
    if pre_hrr:
        if (not hasattr(old._library(), "astra_les_create_wale") or
                hasattr(old._library(), "astra_les_create_hrr")):
            raise ValueError(f"{directory} must contain a WALE build preceding defect HRR")
    elif hasattr(old._library(), "astra_les_create_wale"):
        raise ValueError(f"{directory} must contain a pre-WALE build")
    count = 0
    with TemporaryDirectory() as tmp:
        before, after = Path(tmp)/"before.npz", Path(tmp)/"after.npz"
        labels = ("off", "smagorinsky", "wale") if pre_hrr else ("off", "smagorinsky")
        modes = ["free", "roma", "linear", "sharp", "volume", "reference"]
        if pre_hrr and hasattr(old._library(), "astra_les_trial_bao5"):
            modes.append("bao5")
        cases = product(("periodic", "open", "radiation", "channel"), ("regularized", "recursive"),
                        labels, modes)
        for bc, collision, label, mode in cases:
            sealed = mode in ("volume", "reference")
            if sealed and bc != "periodic":
                continue
            if label == "wale" and (sealed or bc == "channel"):
                continue
            args = {"shape": (18, 13, 12), "dx": .01, "dt": .0004, "nu": .003, "rho": 1.25,
                    **MODELS[label],
                    "collision": collision, "boundary": bc, "velocity": (.25, 0., 0.),
                    "marker_kernel": mode if mode in ("linear", "bao5") else "roma"}
            if bc in ("open", "radiation"):
                args.update(gust_frequency=20., gust_amplitude=.004, ramp_steps=3)
            with old.Flow(**args) as f, Flow(**args) as g:
                if asdict(f.config) != asdict(g.config):
                    raise AssertionError(f"changed legacy configuration for {args}")
                rng = np.random.default_rng(1024)
                v = rng.uniform(-.015, .015, f.shape+(3,))
                r = f.rho+rng.uniform(-.0002, .0002, f.shape)
                x, tri = box((4.81, 4.6, 4.3), (10.97, 8.7, 7.81))
                x *= f.dx
                u = np.broadcast_to((.15, .01, -.01), x.shape)
                for p in (f, g):
                    p.initialize(v, r)
                    if mode == "sharp":
                        p.set_surface(x, tri)
                    elif sealed:
                        p.set_surface(x, tri, interior=True, interior_mass=mode,
                                      bulk_tau=.83 if mode == "volume" else 1.)
                for step in range(1, 7):
                    if sealed or mode == "sharp":
                        surface = x+step*f.dt*u
                        a, b = f.trial_surface(surface, u), g.trial_surface(surface, u)
                    else:
                        markers = () if mode == "free" else (x, u, np.full(len(x), f.dx**2))
                        a, b = f.trial(*markers), g.trial(*markers)
                    f.commit()
                    g.commit()
                    f.save(before)
                    g.save(after)
                    if a.tobytes() != b.tobytes() or before.read_bytes() != after.read_bytes():
                        raise AssertionError(f"legacy mismatch at step {step}, mode {mode}, {args}")
                    count += 1
    print(f"{count} byte-identical force arrays and complete legacy checkpoints")


def walls(out):
    """Same flow parameters and wall motion for all three constitutive options."""
    flat, rotating = [], []
    for name, model in MODELS.items():
        for n in (12, 24, 48):
            result = sheet(n, collision="recursive", marker_kernel="linear", report_sgs=True, **model)
            flat.append(dict(closure=name, **result))
        for n in (4, 8, 16):
            result = couette(n, collision="recursive", report_sgs=True, **model)
            rotating.append(dict(closure=name, **result))
        print(f"{name} wall studies complete", flush=True)
    write_table(out/"sheet.csv", flat)
    write_table(out/"couette.csv", rotating)


def history(folder, cells):
    """Audit the parameters before comparing to the fixed-coefficient archive."""
    config = json.loads((folder/"summary.json").read_text())["config"]
    expected = dict(shape=[cells]*3, dx=2*np.pi/cells, dt=.05/np.ceil(cells/(2*np.pi)),
                    boundary="periodic", origin=[-np.pi]*3, rho=1., nu=1./1600,
                    collision="recursive", **MODELS["wale"])
    for name, value in expected.items():
        if config.get(name) != value:
            raise ValueError(f"incompatible {name} in {folder}")
    with (folder/"history.csv").open(newline="") as stream:
        return [dict(cells=cells, **row) for row in csv.DictReader(stream)]


def score(n, label, values, t, epsilon, reference):
    def column(key):
        return np.array([float(r[key]) for r in values])

    times = column("time")
    steps = column("step")
    dt = .05/np.ceil(n/(2*np.pi))
    if not (len(times) == 201 and np.allclose(times, np.arange(201)*.05, rtol=0., atol=1.e-13)
            and np.allclose(times, steps*dt, rtol=0., atol=1.e-13)):
        raise ValueError(f"incomplete {label} Taylor–Green record on grid {n}")
    energy = column("kinetic_energy")
    if not (np.isfinite(energy).all() and abs(energy[0]-.125) < 1.e-13):
        raise ValueError(f"invalid {label} Taylor–Green energy on grid {n}")
    rate = -np.gradient(energy, times, edge_order=2)
    if not np.allclose(rate, column("dissipation"), rtol=0., atol=1.e-12):
        raise ValueError("inconsistent dissipation history")
    peak = 1+np.argmax(rate[1:])

    def rms(signal, target):
        diff = np.interp(t[1:], times, signal)-target[1:]
        return np.sqrt(np.mean(diff**2))

    return {
        "closure": label, "cells": n, "steps": int(steps[-1]),
        "peak_time": times[peak], "peak_dissipation": rate[peak],
        "rms_dissipation_error": rms(rate, epsilon), "rms_energy_error": rms(energy, reference),
        "final_energy": energy[-1], "final_relative_error": energy[-1]/reference[-1]-1.,
        "startup_dissipation": rate[0], "max_mean_nu_sgs": column("nu_sgs_mean").max(),
        "max_local_nu_sgs": column("nu_sgs_max").max(), "max_mass_error": abs(column("mass_error")).max(),
        "max_mach": column("peak_mach").max(),
    }


def vortices(root, out):
    """Use identical energy differences and the 14 nonzero reference times."""
    t, epsilon = np.loadtxt(HERE/"reference_tgv.csv", delimiter=",", skiprows=1, unpack=True)
    te, reference = np.loadtxt(HERE/"reference_energy.csv", delimiter=",", skiprows=1, unpack=True)
    if not np.array_equal(t, te) or len(t) != 15:
        raise ValueError("incompatible Taylor–Green reference times")
    with (HERE/"results"/"recursive"/"tgv_history.csv").open(newline="") as stream:
        archived = list(csv.DictReader(stream))
    samples, summary = [], []
    for n in GRIDS:
        rows = history(root/f"tgv{n}", n)
        samples.extend(rows)
        baseline = [row for row in archived if int(row["cells"]) == n]
        for label, values in (("smagorinsky", baseline), ("wale", rows)):
            summary.append(score(n, label, values, t, epsilon, reference))
    write_table(out/"tgv_history.csv", samples)
    write_table(out/"tgv_summary.csv", summary)


def figure(out):
    """Use archived source curves directly. No smoothing or peak alignment."""
    from validation_report import BLUE, INK, ORANGE, plt, save

    fig, (wall, kinetic, rate) = plt.subplots(1, 3, figsize=(13.6, 4.2), layout="constrained")
    for axis in (wall, kinetic, rate):
        axis.grid(axis="y", alpha=.2)
        axis.set_axisbelow(True)
    annulus = np.genfromtxt(out/"couette.csv", names=True, dtype=None, encoding="utf-8", delimiter=",")
    for model, folder, color in (("Smagorinsky", HERE/"results"/"recursive", BLUE), ("WALE", out, ORANGE)):
        rows = annulus[annulus["closure"] == model.lower()]
        for where, fmt, name in (("inner", "-o", "moving"), ("outer", "--s", "fixed")):
            wall.semilogy(rows["cells"], rows[where+"_mean_sgs_ratio"], fmt, color=color, ms=5,
                          label=model+" · "+name)
        flow = np.genfromtxt(folder/"tgv_history.csv", names=True, delimiter=",")
        flow = flow[flow["cells"] == 64]
        kinetic.plot(flow["time"], flow["kinetic_energy"], lw=2, color=color, label=model)
        late = flow[flow["time"] >= .5]
        rate.plot(late["time"], late["dissipation"], lw=2, color=color, label=model)
    for axis, name in ((kinetic, "energy"), (rate, "tgv")):
        t, y = np.loadtxt(HERE/f"reference_{name}.csv", delimiter=",", skiprows=1, unpack=True)
        axis.plot(t, y, "o", mfc="white", mec=INK, ms=5, label="Reference")
        axis.set(xlim=(0. if axis == kinetic else .5, 10.1), xlabel="Convective time")
    wall.set(title="Rotating annulus", ylabel="Mean eddy / molecular viscosity",
             xticks=[4, 8, 16], xlabel="Grid intervals across gap", ylim=(1.e-8, .008))
    kinetic.set(title="Taylor–Green energy · 64³", ylabel="Kinetic energy per unit mass")
    rate.set(title="Taylor–Green decay · 64³", ylabel="Energy loss rate", ylim=(0., .014))
    wall.legend(loc="lower left", fontsize=8.4, frameon=True, framealpha=.95, edgecolor="none")
    kinetic.legend(loc="lower left", fontsize=9)
    rate.legend(loc="upper left", fontsize=9)
    save(fig, out/"comparison.svg")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    task = parser.add_mutually_exclusive_group(required=True)
    task.add_argument("--out", type=Path, help="new study folder")
    task.add_argument("--compare-legacy", type=Path, metavar="LES",
                      help="compare checkpoints with the wrapper and library in a trusted pre-WALE les folder")
    task.add_argument("--compare-pre-hrr", type=Path, metavar="LES",
                      help="compare with a trusted WALE build preceding defect HRR")
    parser.add_argument("--reuse-tgv", type=Path, help="existing WALE folders tgv32 and tgv64 under this root")
    parser.add_argument("--plot", action="store_true", help="include comparison.svg using Matplotlib")
    args = parser.parse_args()
    if args.compare_legacy or args.compare_pre_hrr:
        if args.reuse_tgv or args.plot:
            parser.error("--reuse-tgv and --plot need --out")
        return legacy(args.compare_legacy or args.compare_pre_hrr, pre_hrr=bool(args.compare_pre_hrr))
    args.out.mkdir(parents=True, exist_ok=False)
    root = args.reuse_tgv
    if root is None:
        root = args.out/"raw"
        for n in GRIDS:
            run(n, 1, out=root/f"tgv{n}", collision="recursive", **MODELS["wale"])
    vortices(root, args.out)
    walls(args.out)
    if args.plot:
        figure(args.out)


if __name__ == "__main__":
    main()
