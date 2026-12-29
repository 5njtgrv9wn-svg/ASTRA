#!/usr/bin/env python3
"""Compare first-cell axial velocity and streamwise shear at the CRM wing root."""
import argparse
from contextlib import ExitStack
import csv
import math
from pathlib import Path

if __package__:
    from . import crm_loads, wall_loads, walls
    from .memory import require
else:
    import crm_loads, wall_loads, walls
    from memory import require


def prefix(row, sign):
    """Number of consecutive negative samples extending away from the junction."""
    return next((i for i, sample in enumerate(row) if sample[sign] >= 0), len(row))


def measure(x, rows, points):
    """Use the same i stations as solver/tools/separation.py, with two wall masks."""
    le = x.index(min(x))
    chord = max(x) - x[le]
    require(chord > 0 and 0 < le < len(x)-1, "unexpected root section")
    stations = [i for i in range(le) if x[le]+.5*chord <= x[i] <= max(x)-.002*chord]
    require(len(stations) >= 2, "insufficient upper root stations")
    result = dict(chord=chord,stations=len(stations))
    for side in ("wing","fuselage"):
        strip = []
        u_area, cf_area, different = [], [], []
        for i in stations:
            samples = rows[side][i]
            nu, nc = prefix(samples,0), prefix(samples,1)
            nodes = points[side][i]
            width = math.dist(nodes[0],nodes[nu])
            strip.append((x[i],width))
            u_area.extend(r[2] for r in samples[:nu])
            cf_area.extend(r[2] for r in samples[:nc])
            different.extend(r[2] for r in samples[min(nu,nc):max(nu,nc)])
        projected = math.fsum(.5*(p[1]+q[1])*abs(q[0]-p[0]) for p,q in zip(strip,strip[1:]))
        for key, area in (("strip",projected),("u",math.fsum(u_area)),
                          ("cf",math.fsum(cf_area)),("disagree",math.fsum(different))):
            result[f"{side}_{key}"] = area / chord**2
    for key in ("strip","u","cf","disagree"):
        result["both_"+key] = result["wing_"+key]+result["fuselage_"+key]
    return result


def read_solution(grid, folder, case):
    g = walls.read_grid(grid)
    info = walls.read(grid,"grid.json")
    ni,nj,nk = g.cells[0]
    expected = [(0,[(0,ni),(0,nj),(-1,1)]),(0,[(0,ni),(-1,1),(0,nk)])]
    require(info["pass"] is True and info["wall_names"][:2]==["fuselage","wing"] and
            [(b,list(map(tuple,r))) for b,r in g.walls[:2]] == expected, "unexpected root topology")
    with ExitStack() as stack:
        meta,surface,_ = walls.solution(folder,g.cells,stack)
        require(meta["case"] == case["name"] and meta["status"] == "converged",
                f"{folder} needs the converged CRM solution")
        velocity = wall_loads.volume_samples(folder,g,case,stack,"u")
        rows,points = {},{}
        patches = walls.wall_patches(grid,g,info,stack)
        row = 0
        for name in ("fuselage","wing"):
            _,_,(wall,inner,(nx,ny),_) = next(patches)
            wing = name == "wing"
            # NMF order is (k,i) on the wing and (i,j) on the body.
            rows[name] = [[] for _ in range(ni)]
            points[name] = [[wall[i*(nx+1)+s if wing else s*(nx+1)+i]
                             for s in range((nx if wing else ny)+1)] for i in range(ni)]
            for b in range(ny):
                for a in range(nx):
                    m = a + b*(nx+1)
                    ids = (m,m+1,m+nx+1,m+nx+2)
                    area,centre = walls.face_metrics([wall[t] for t in ids],[inner[t] for t in ids])
                    row += 1
                    _,cf,_ = walls.surface_sample(folder.name,surface,name,centre,row)
                    rows[name][b if wing else a].append((next(velocity),cf,area))
    require(all(p[0]==q[0] for p,q in zip(points["wing"],points["fuselage"])),
            "wing and fuselage do not share the root")
    result = measure([p[0][0] for p in points["wing"]],rows,points)
    return dict(level=info["level"],run=folder.name,model=meta["turbulence"],
                a1=meta["sst_a1"],qcr=meta["qcr"],limiter=meta["limiter"],
                alpha_deg=meta["alpha_deg"],**result)


def collect(archive):
    case = walls.read(crm_loads.ROOT/"cases","crm_wbt.json")
    results = []
    for entry in crm_loads.manifest():
        path = Path(entry["run"])
        record = read_solution(archive/"grids"/path.parent,archive/"runs"/path,case)
        require(record["model"]==entry["turbulence"] and record["a1"]==float(entry["sst_a1"])
                and record["level"]==path.parent.name and record["limiter"]==entry["limiter"]
                and abs(record["alpha_deg"]-float(entry["alpha_deg"]))<=1e-7
                and (not entry["qcr"] or str(record["qcr"])==entry["qcr"]),
                f"{path} differs from the archived configuration")
        results.append(record)
    return results


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True,help="CRM grids and runs root")
    p.add_argument("--out",type=Path,required=True,help="new CSV file")
    args = p.parse_args()
    if args.out.exists() or args.out.suffix.lower() != ".csv":
        p.error("choose a new CSV file")
    try:
        results = collect(args.archive)
        args.out.parent.mkdir(parents=True,exist_ok=True)
        wall_loads.save(args.out,results)
        print(len(results),"wing-root comparisons")
    except (OSError,KeyError,ValueError,IndexError,TypeError,ArithmeticError,csv.Error) as e:
        p.error(str(e))
