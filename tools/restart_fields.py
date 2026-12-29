#!/usr/bin/env python3
"""Compare CPU and Metal evaluations of the same saved single-precision SSTm state."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import struct

if __package__:
    from .memory import require
    from .wall_loads import save
else:
    from memory import require
    from wall_loads import save


def read(folder,name):
    return json.loads((folder/name).read_text(encoding="utf-8"))


def compare(reference, replay, cells):
    """Check the seven restart arrays exactly. Measure changes in the derived viscosity."""
    hashes = [hashlib.sha256(),hashlib.sha256()]
    counts = Counter()
    peak = relative = 0.
    words = struct.Struct("<I")
    fp = struct.Struct("<f")
    with reference.open("rb") as first, replay.open("rb") as second:
        for v in ("rho","u","v","w","dp","k","omega","mut"):
            remaining = cells
            while remaining:
                n = min(remaining,65536)
                a,b = first.read(4*n),second.read(4*n)
                require(len(a) == len(b) == 4*n, "truncated "+v+" array")
                hashes[0].update(a)
                hashes[1].update(b)
                remaining -= n
                if v != "mut":
                    require(a == b, "restart changed the "+v+" array")
                    continue
                # Positive finite IEEE-754 values increase in unsigned bit order.
                for (x,),(y,) in zip(words.iter_unpack(a),words.iter_unpack(b)):
                    require(x < 0x7f800000 and y < 0x7f800000, "invalid SST viscosity")
                    counts[abs(x-y)] += 1
                    if x != y:
                        u = fp.unpack(words.pack(x))[0]
                        w = fp.unpack(words.pack(y))[0]
                        peak = max(peak,abs(u-w))
                        relative = max(relative,abs(u-w)/max(u,w))
        require(not first.read(1) and not second.read(1), "extra volume data")
    require(cells > 0 and sum(counts.values()) == cells, "unexpected viscosity count")
    return dict(cells=cells,primary_values_matched=7*cells,mut_changed=cells-counts[0],
                mut_max_abs=peak,mut_max_relative=relative,mut_max_steps=max(counts),
                mut_step_counts=" ".join(f"{k}={counts[k]}" for k in sorted(counts)),
                reference_sha256=hashes[0].hexdigest(),replay_sha256=hashes[1].hexdigest())


def check(reference, replay, device):
    info = read(reference,"fields.json")
    src, dst = [read(p,"status.json") for p in (reference,replay)]
    require(info == read(replay,"fields.json") and info["type"] == "float32"
            and info["byte_order"] == "little" and info["cells"] == src["cells"]
            and info["variables"] == ["rho","u","v","w","dp","k","omega","mut"]
            and info["order"] == "variable, block, k, j, i (i fastest); interior cells only",
            "incompatible field layout or units")
    require(src["status"] == "converged" and src["device"] == "gpu"
            and src["precision"] == "single" and src["turbulence"] == "SSTm"
            and dst["status"] == "stalled" and dst["iterations"] == 1 and dst["device"] == device,
            "expected a converged Metal state and a one-record replay on "+device)
    for key in ("case","blocks","cells","equations","precision","limiter","flux","qcr",
                "turbulence","sst_a1","farfield_vortex"):
        require(src[key] == dst[key], "different "+key)
    require(math.isclose(src["alpha_deg"],dst["alpha_deg"],abs_tol=1e-8), "different incidence")
    stats = compare(reference/"fields.bin",replay/"fields.bin",src["cells"])
    return dict(device=device,**stats)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference",type=Path,help="converged single-precision Metal run")
    p.add_argument("replays",type=Path,help="folder containing cpu and gpu one-record runs")
    p.add_argument("--out",type=Path,required=True,help="new comparison CSV")
    a = p.parse_args()
    try:
        rows = [check(a.reference,a.replays/dev,dev) for dev in ("cpu","gpu")]
        save(a.out,rows)
        for r in rows:
            print(r["device"],r["primary_values_matched"],"primary values match,",
                  r["mut_changed"],"eddy viscosities differ, at most",r["mut_max_steps"],"float32 steps")
    except (ArithmeticError,ValueError,TypeError,OSError,KeyError,IndexError,struct.error) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
