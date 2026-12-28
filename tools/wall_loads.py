#!/usr/bin/env python3
"""Integrate Cp from an ASTRA surface file and check per-wall pressure drag."""
import argparse
from contextlib import ExitStack
import csv
import math
from pathlib import Path
import sys

if __package__:
    from . import walls
    from .memory import read_grid, require
    from .wall_geometry import face_metrics
else:
    import walls
    from memory import read_grid, require
    from wall_geometry import face_metrics

PRESSURE_TOL = 1e-7
SUM_TOL = 1e-8
COEFFICIENTS = ("cl","cd","cd_pressure","cd_friction","cm","cy")


def triangle(a,b,c):
    u = [x-y for x,y in zip(b,a)]
    v = [x-y for x,y in zip(c,a)]
    return tuple(.5*(u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3]) for i in range(3))


def geometry(quad, inner, side):
    """Sum two oriented triangles. Quadrilateral nodes are in increasing local index order."""
    a,b,c,d = quad
    sign = 1 if side.endswith("+") else -1
    vec = tuple(sign*(u+v) for u,v in zip(triangle(a,b,d),triangle(a,d,c)))
    area,centre = face_metrics(quad,inner)
    require(math.isclose(math.hypot(*vec),area,rel_tol=1.e-10), "triangle and diagonal areas differ")
    require(sum(n*sum(x-y for x,y in zip(col,inside))
                for n,col,inside in zip(vec,zip(*quad),zip(*inner)))>0, "face does not point out of the fluid")
    return centre,vec,area


def statistics(points):
    """Area-weighted discrete quantiles, fractions and pressure vector."""
    require(len(points)>0,"empty wall")
    a = math.fsum(row[1] for row in points)
    require(math.isfinite(a) and a>0,"invalid wall area")
    points.sort(key=lambda r:r[0])
    cumulative = 0.
    median = p95 = None
    for y,area,*_ in points:
        cumulative += area
        if median is None and cumulative>=.5*a:
            median=y
        if p95 is None and cumulative>=.95*a:
            p95=y
    def above(limit):
        return math.fsum(r[1] for r in points if r[0]>limit)/a
    return dict(faces=len(points),area=a,yplus_p50=median,yplus_p95=p95,yplus_max=points[-1][0],
                yplus_above_1=above(1),yplus_above_2=above(2),
                cf_negative=math.fsum(r[1] for r in points if r[2]<0)/a,
                fx=math.fsum(r[3] for r in points),fz=math.fsum(r[4] for r in points))


def summarize(run, meta, forces, ref_area, level, points):
    alpha = math.radians(meta["alpha_deg"])
    saved = forces["walls"]
    require(set(saved)==set(points) and "total" not in points, "inconsistent wall names")
    whole = forces["total"]
    for c in COEFFICIENTS:
        require(abs(math.fsum(s[c] for s in saved.values())-whole[c])<=SUM_TOL,
                f"{run} wall sum differs for {c}")
    rows = []
    for name in [*points,"total"]:
        q = whole if name=="total" else saved[name]
        stats = statistics([v for records in points.values() for v in records] if name=="total" else points[name])
        px,pz = stats.pop("fx")/ref_area,stats.pop("fz")/ref_area
        cdp = math.cos(alpha)*px+math.sin(alpha)*pz
        clp = -math.sin(alpha)*px+math.cos(alpha)*pz
        require(abs(q["cd_pressure"]+q["cd_friction"]-q["cd"])<=SUM_TOL, f"{run} {name} drag split differs")
        gap = cdp-q["cd_pressure"]
        require(all(math.isfinite(v) for v in (cdp,clp,gap)), "non-finite integrated load")
        rows.append(dict(case=meta["case"],level=level,run=run,wall=name,status=meta["status"],
                         device=meta["device"],precision=meta["precision"],flux=meta["flux"],limiter=meta["limiter"],
                         model=meta["turbulence"],qcr=meta["qcr"],a1=meta["sst_a1"],alpha_deg=meta["alpha_deg"],
                         ref_area=ref_area,**stats,cl_from_cp=clp,cd_from_cp=cdp,cd_pressure=q["cd_pressure"],
                         difference=gap,cd_friction=q["cd_friction"],cd=q["cd"],cl=q["cl"],cm=q["cm"],
                         passed=abs(gap)<=PRESSURE_TOL))
    return rows


def audit(grid, case, runs):
    ref_area = case["reference"]["area"]
    require(math.isfinite(ref_area) and ref_area>0, "invalid case reference area")
    require(runs and len({d.name for d in runs})==len(runs), "choose distinct run names")
    g = read_grid(grid)
    info = walls.read(grid,"grid.json")
    require(info["pass"] is True and not g.two_d and g.wall_faces>0, "need a checked 3D mesh with walls")
    row = 0
    results = []
    with ExitStack() as stack:
        for folder in runs:
            meta,records,_ = walls.solution(folder,g.cells,stack)
            require(meta["case"]==case["name"] and meta["status"]=="converged",
                    f"{folder} needs a converged solution of the specified case")
            results.append((folder,meta,records,{}))
        for _,name,(wall,inner,(nx,ny),side) in walls.wall_patches(grid,g,info,stack):
            for j in range(ny):
                for i in range(nx):
                    k = i+(nx+1)*j
                    ids = (k,k+1,k+nx+1,k+nx+2)
                    centre,v,area = geometry([wall[n] for n in ids],[inner[n] for n in ids],side)
                    row += 1
                    for folder,_,records,points in results:
                        cp,cf,yp = walls.surface_sample(folder.name,records,name,centre,row)
                        points.setdefault(name,[]).append((yp,area,cf,cp*v[0],cp*v[2]))
        require(row==g.wall_faces,"wrong number of mesh faces")
        summary = []
        for folder,meta,records,points in results:
            require(next(records,None) is None,f"extra surface samples in {folder}")
            forces = walls.read(folder,"forces.json")
            summary.extend(summarize(folder.name,meta,forces,ref_area,info["level"],points))
    return summary


def save(path,results):
    with path.open("x",encoding="utf8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(results[0]),lineterminator="\n")
        writer.writeheader()
        # Preserve round-trip float precision for differences between meshes.
        writer.writerows(results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case",type=Path,required=True,help="case JSON used for reference area")
    p.add_argument("--grid",type=Path,required=True,help="checked 3D grid folder")
    p.add_argument("--out",type=Path,required=True,help="new CSV file")
    p.add_argument("runs",type=Path,nargs="+",help="converged runs sharing the exact grid and case")
    args = p.parse_args()
    if args.out.exists() or args.out.suffix.lower()!=".csv":
        p.error("choose a new CSV file")
    try:
        results = audit(args.grid,walls.read(args.case.parent,args.case.name),args.runs)
        args.out.parent.mkdir(parents=True,exist_ok=True)
        save(args.out,results)
        failed = sum(not r["passed"] for r in results)
        print(f"{len(results)} pressure drag checks, {failed} outside {PRESSURE_TOL:g}")
        return int(failed>0)
    except (OSError,ValueError,KeyError,ArithmeticError,IndexError,TypeError,csv.Error) as e:
        p.error(str(e))


if __name__=="__main__":
    sys.exit(main())
