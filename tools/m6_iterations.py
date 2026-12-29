#!/usr/bin/env python3
"""Check force windows and wall pressures through a steady M6 iteration history."""
import argparse
from contextlib import ExitStack
import csv
import math
from pathlib import Path
import struct

if __package__:
    from . import m6_a606 as m6
    from . import wall_loads, walls
    from .m6_pair import outer
    from .memory import read_grid, require
else:
    import m6_a606 as m6
    import wall_loads, walls
    from m6_pair import outer
    from memory import read_grid, require

ROOT = Path(__file__).resolve().parents[1]


def windows(history):
    """Return disjoint complete windows working back from the last iteration."""
    require(len(history) >= 1000 and all(int(r["iter"]) == i and
            all(math.isfinite(float(v)) for v in r.values()) for i,r in enumerate(history,1)),
            "expected a continuous, finite history of at least 1,000 iterations")
    rows = []
    for end in range(len(history),999,-1000):
        window = history[end-1000:end]
        row = dict(first=end-999,last=end)
        for key in ("cl","cd"):
            values = [float(r[key]) for r in window]
            row[key+"_min"],row[key+"_max"] = min(values),max(values)
            row[key+"_range"] = max(values)-min(values)
        row["forces_steady"] = row["cl_range"] < .001 and row["cd_range"] < 5.e-5
        for key in ("rho","mom","energy","k","omega"):
            row["res_"+key+"_mean"] = math.fsum(float(t["res_"+key]) for t in window)/1000
        rows.append(row)
    return rows[::-1]


def wall_points(grid,info,g):
    """Cache wall projections and the pressure-drag integral weights in file order."""
    case = m6.case(ROOT)
    alpha = math.radians(case["alpha_deg"])
    samples,weights = [],[]
    with ExitStack() as stack:
        for block,name,(wall,inner,(n,m),side) in walls.wall_patches(grid,g,info,stack):
            require((block == 0) == (name == "wing") and side == "j−", "wrong M6 wall")
            for j in range(m):
                for i in range(n):
                    k = j*(n+1)+i
                    index = (k,k+1,k+n+1,k+n+2)
                    x,v,_ = wall_loads.geometry([wall[l] for l in index],[inner[l] for l in index],side)
                    weights.append((v[0]*math.cos(alpha)+v[2]*math.sin(alpha))/case["reference"]["area"])
                    if block == 0:
                        samples.append((len(weights)-1,x))
    require(len(weights) == g.wall_faces and samples, "missing wall points")
    return samples,weights


def point_values(grid,g,folder,points,obs,history,final):
    status = walls.read(folder,"status.json")
    step = status["iterations"]
    require(isinstance(step,int) and 1 <= step <= len(history) and
            status["status"] in ("running","converged","stalled") and
            all(status[k] == final[k] for k in ("case","cells","blocks","turbulence","sst_a1","device",
                "precision","commit","limiter","flux","alpha_deg","equations","qcr")),
            "checkpoint belongs to another calculation")
    samples,weights = points
    with ExitStack() as stack:
        cp = list(wall_loads.volume_samples(folder,g,m6.case(ROOT),stack))
    require(len(cp) == len(weights),"missing wall values")
    pressure = math.fsum(a*b for a,b in zip(weights,cp))
    h = history[step-1]
    require(int(h["iter"]) == step and float(h["alpha"]) == status["alpha_deg"] and
            all(math.isclose(status["residual"][k],float(h["res_"+k]),rel_tol=6.e-7)
                for k in ("rho","mom","energy","k","omega")),
            "residuals differ from history at step "+str(step))
    gap = pressure-float(h["cd_pressure"])
    require(abs(gap) < 1e-7,"pressure drag differs from history at step "+str(step))
    wall = [(y,x,z,cp[i]) for i,(x,y,z) in samples]
    curves = m6.project(grid,wall)
    vals = {(e,s,x):m6.linear(curves[e,s],x)[0] for e,s,x in obs}
    def error(group):
        return m6.rms([v-obs[k] for k,v in vals.items() if group is None or outer(k) == group])
    return dict(iteration=step,cl=float(h["cl"]),cd=float(h["cd"]),cd_pressure=float(h["cd_pressure"]),
                cdp_gap=gap,rms_cp=error(None),outer_front_rms=error(True),other_rms=error(False),
                field_sha256=m6.digest(folder/"fields.bin"),a1=status["sst_a1"],status=status["status"]),vals


def analyze(grid,run,checkpoints):
    g = read_grid(grid)
    info = walls.read(grid,"grid.json")
    status = walls.read(run,"status.json")
    history = list(m6.rows(run/"history.csv"))
    require(info["case"] == "onera_m6" and info["pass"] and
            m6.CELLS[info["level"]] == status["cells"] == info["cells_total"] and
            status["case"] == m6.NAME and status["turbulence"] == "SSTm" and
            status["status"] in ("converged","stalled") and status["alpha_deg"] == 6.06
            and status["iterations"] == len(history), "expected a completed 6.06 degree M6 run")
    intervals = windows(history)
    ref = m6.targets(ROOT)
    obs = {(e,s,x):v for (e,s),line in ref.items() for x,v in line}
    coords = wall_points(grid,info,g)
    values,stats = {},[]
    for folder in [*checkpoints,run]:
        row,vals = point_values(grid,g,folder,coords,obs,history,status)
        row["mesh"] = info["level"]
        i = row["iteration"]
        require(i not in values, "duplicate iteration")
        values[i] = vals
        stats.append(row)
    stats.sort(key=lambda r:r["iteration"])
    last = values[len(history)]
    curves = m6.sections(grid,run)[0]
    diff = max(abs(m6.linear(curves[e,s],x)[0]-p) for (e,s,x),p in last.items())
    require(diff < 1e-6, "volume and surface tap values disagree")
    for row in stats:
        data = values[row["iteration"]]
        row["rms_to_last"] = m6.rms([v-last[k] for k,v in data.items()])
    table = []
    for k,v in obs.items():
        e,s,x = k
        selected = {"iter_"+str(i):values[i][k] for i in sorted(values)}
        spread = max(selected.values())-min(selected.values())
        table.append(dict(eta=e,side=s,x_c=x,observed=v,**selected,cp_range=spread))
    return intervals,stats,table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--grid",type=Path,required=True)
    p.add_argument("--run",type=Path,required=True,help="finished solution folder")
    p.add_argument("--out",type=Path,required=True,help="new folder for three CSV tables")
    p.add_argument("--checkpoints",type=Path,nargs="+",default=[],
                   help="folders with matched fields.bin, fields.json and status.json during this run")
    a = p.parse_args()
    try:
        require(not a.out.exists() and not a.out.is_symlink(), "choose a new output folder")
        results = analyze(a.grid,a.run,a.checkpoints)
        a.out.mkdir(parents=True)
        for name,rows in zip(("m6_windows","m6_states","m6_state_taps"),results):
            wall_loads.save(a.out/(name+".csv"),rows)
            print(name,len(rows),"rows")
    except (OSError,ValueError,ArithmeticError,TypeError,KeyError,IndexError,csv.Error,struct.error) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
