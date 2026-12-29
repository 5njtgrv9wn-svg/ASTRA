"""Isolate transverse artifacts when a uniform gust crosses three pairs of faces.

Read the existing 3-D duct configuration. Drop its initial randomness and
record the span at x/c=1.5. In the second case, extend the box through
the periodic span to remove the spanwise refinement faces.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from refined_les import RefinedFlow
from refinement_gust import fit
from refinement_study import hashes, table, write


def compare(root, whole):
    source = root/"gust-radiation-16-3d"/"summary.json"
    report = json.loads(source.read_text())
    identities = hashes()
    if identities != report["sha256"]:
        raise ValueError("use the same build as the seeded three-dimensional gust run")
    seed = report["results"]
    cfg = dict(seed["options"])
    lo, hi = [list(x) for x in seed["fine_box"]]
    span = cfg["shape"][1]
    centre = (lo[1]+hi[1])//2
    if whole:
        lo[1], hi[1] = 0, span-1
    i, monitor, k = seed["probes"][1]
    sites = np.array([[i, y, k] for y in range(span)], dtype=int)
    mirror = (2*centre-sites[:, 1]) % span
    n, dt = seed["steps"], cfg["dt"]
    gust = cfg["gust_amplitude"]
    hz = cfg["gust_frequency"]
    t = np.arange(1, n+1)*dt
    pressure = np.empty((n, span))
    u = np.empty((n, span, 3))
    key = "symmetry-span" if whole else "symmetry-local"
    out = root/key
    out.mkdir(parents=True, exist_ok=False)
    start = time.perf_counter()
    with RefinedFlow(**cfg, fine_box=(lo, hi)) as f:
        for j in range(n):
            f.trial()
            f.commit()
            data = f.probes(sites)
            pressure[j] = data["pressure"]
            u[j] = data["velocity"]
            if j % 2000 == 1999:
                print(j+1, "steps", flush=True)
    elapsed = time.perf_counter()-start
    if identities != hashes():
        raise RuntimeError("solver changed during validation")
    wave = t*hz
    peaks = []
    for cycle in range(1, seed["periods"]+1):
        select = (wave > cycle-1+1.e-10) & (wave <= cycle+1.e-10)
        a, b = u[select], pressure[select]
        peaks.append(dict(
            cycle=cycle, samples=int(select.sum()),
            peak_spanwise_m_s=np.max(abs(a[..., 1])),
            peak_spanwise_centre_m_s=np.max(abs(a[:, centre, 1])),
            reflection_velocity_error_m_s=np.max(abs(a-a[:, mirror]*[1., -1., 1.])),
            reflection_pressure_error_Pa=np.max(abs(b-b[:, mirror])),
            vertical_span_range_m_s=np.max(np.ptp(a[..., 2], axis=1)),
            pressure_span_range_Pa=np.max(np.ptp(b, axis=1))))
    if sum(row["samples"] for row in peaks) != n:
        raise ArithmeticError("cycle boundaries are inconsistent")
    tail = slice(seed["tail_start"]-1, None)
    signal = fit(t[tail], u[tail, :, 2])[0]
    side = fit(t[tail], u[tail, :, 1])[0]
    measured = signal[monitor]
    uniform = seed["response"][1]["uniform"]["amplitude_m_s"]
    profile = [dict(y=y, vertical_m_s=abs(signal[y]), spanwise_m_s=abs(side[y]),
                    max_spanwise_m_s=np.max(abs(u[tail, y, 1])),
                    vertical_phase_vs_monitor_deg=np.angle(signal[y]/measured, deg=True))
               for y in range(span)]
    table(out/"cycles.csv", peaks)
    table(out/"span.csv", profile)
    digest = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    totals = dict(name=key, seconds=elapsed, sha256=identities, analysis_sha256=digest,
                  options=cfg, fine_box=(lo, hi), steps=n, centre=centre,
                  station=[i, monitor, k], monitor_peak_spanwise_m_s=np.max(abs(u[tail, monitor, 1])),
                  monitor_vertical_m_s=abs(measured), change_vs_uniform=abs(measured)/uniform-1.,
                  vertical_range_over_gust=np.ptp(abs(signal))/gust,
                  spanwise_peak_over_gust=np.max(abs(side))/gust,
                  peak_symmetry_error_m_s=max(d["reflection_velocity_error_m_s"] for d in peaks),
                  peak_symmetry_error_Pa=max(d["reflection_pressure_error_Pa"] for d in peaks))
    write(out/"summary.json", totals)
    print(key, f"{elapsed:.3f} s", flush=True)


if __name__ == "__main__":
    arguments = argparse.ArgumentParser(description=__doc__)
    arguments.add_argument("--out", required=True, type=Path)
    arguments.add_argument("--full-span", action="store_true")
    options = arguments.parse_args()
    compare(options.out, options.full_span)
