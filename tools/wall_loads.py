#!/usr/bin/env python3
"""Integrate Cp from an ASTRA surface file and check per-wall pressure drag."""
import argparse
from contextlib import ExitStack
import csv
import math
import mmap
from pathlib import Path
import struct
import sys
from typing import NamedTuple, Optional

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
SAMPLE_TOL = 6e-7  # Seven significant digits in surface.csv plus float32 storage.
COEFFICIENTS = ("cl","cd","cd_pressure","cd_friction","cm","cy")


class Sample(NamedTuple):
    yplus: float
    area: float
    cf: float
    fx: float
    fz: float
    cp_error: Optional[float] = None
    cp_scaled: Optional[float] = None


def volume_samples(folder, grid, case, stack, field="cp"):
    """Stream first-cell Cp or axial velocity in NMF wall order."""
    require(field in ("cp","u"), "expected cp or u")
    data = walls.read(folder, "fields.json")
    variables = data["variables"]
    require(data["type"] == "float32" and data["byte_order"] == "little" and
            data["order"] == "variable, block, k, j, i (i fastest); interior cells only" and
            variables == ["rho", "u", "v", "w", "dp", "k", "omega", "mut"],
            f"{folder} unexpected volume layout")
    units = data["units"]
    speed = units["speed"]
    require(units["rho_inf"] == 1 and units["equations"] in ("incompressible", "compressible")
            and math.isfinite(speed) and speed > 0
            and math.isclose(speed, 1 if units["equations"]=="incompressible" else case["mach"]),
            f"{folder} incompatible reference state")
    q = 0.5 * speed**2
    start = 0
    offsets = []
    for dims, info in zip(grid.cells, data["blocks"]):
        require(tuple(info["cells"]) == dims and info["offset"] == start,
                f"{folder} wrong block dimensions or offset")
        offsets.append(start)
        start += math.prod(dims)
    require(len(offsets) == len(grid.cells) == len(data["blocks"]) and start == data["cells"],
            f"{folder} inconsistent number of blocks or cells")
    f = stack.enter_context((folder/"fields.bin").open("rb"))
    raw = stack.enter_context(mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ))
    require(len(raw) == 4*start*len(variables), f"{folder} wrong volume file size")
    slab = start * variables.index("dp" if field == "cp" else "u")
    scale = q if field == "cp" else 1.
    for b, ranges in grid.walls:
        dims = grid.cells[b]
        n, = (i for i,(a,z) in enumerate(ranges) if a < 0 or z > dims[i])
        p, r = (n+1)%3, (n+2)%3
        stride = (1, dims[0], dims[0]*dims[1])
        normal = 0 if ranges[n][0] < 0 else dims[n]-1
        base = slab + offsets[b] + normal*stride[n]
        for j in range(*ranges[r]):
            for i in range(*ranges[p]):
                cell = base + i*stride[p] + j*stride[r]
                value = struct.unpack_from("<f", raw, 4*cell)[0] / scale
                require(math.isfinite(value), f"{folder} invalid wall-adjacent {field}")
                yield value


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
    a = math.fsum(row.area for row in points)
    require(math.isfinite(a) and a>0,"invalid wall area")
    points.sort(key=lambda r:r.yplus)
    cumulative = 0.
    median = p95 = None
    for y,area,*_ in points:
        cumulative += area
        if median is None and cumulative>=.5*a:
            median=y
        if p95 is None and cumulative>=.95*a:
            p95=y
    def above(limit):
        return math.fsum(r.area for r in points if r.yplus>limit)/a
    result = dict(faces=len(points),area=a,yplus_p50=median,yplus_p95=p95,yplus_max=points[-1].yplus,
                  yplus_above_1=above(1),yplus_above_2=above(2),
                  cf_negative=math.fsum(r.area for r in points if r.cf<0)/a,
                  fx=math.fsum(r.fx for r in points),fz=math.fsum(r.fz for r in points))
    if points[0].cp_error is not None:
        result.update(cp_max_abs=max(r.cp_error for r in points),
                      cp_max_scaled=max(r.cp_scaled for r in points))
    return result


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
                         passed=abs(gap)<=PRESSURE_TOL and stats.get("cp_max_scaled",0)<=SAMPLE_TOL))
    return rows


def audit(grid, case, runs, check_volume=False):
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
            samples = volume_samples(folder,g,case,stack) if check_volume else None
            results.append((folder,meta,records,{},samples))
        for _,name,(wall,inner,(nx,ny),side) in walls.wall_patches(grid,g,info,stack):
            for j in range(ny):
                for i in range(nx):
                    k = i+(nx+1)*j
                    ids = (k,k+1,k+nx+1,k+nx+2)
                    centre,v,area = geometry([wall[n] for n in ids],[inner[n] for n in ids],side)
                    row += 1
                    for folder,_,records,points,samples in results:
                        cp,cf,yp = walls.surface_sample(folder.name,records,name,centre,row)
                        gap = scaled = None
                        if samples is not None:
                            value = next(samples, None)
                            require(value is not None, f"{folder} missing volume sample at face {row}")
                            gap = abs(cp-value)
                            scaled = gap/max(1.,abs(value))
                        points.setdefault(name,[]).append(Sample(yp,area,cf,cp*v[0],cp*v[2],gap,scaled))
        require(row==g.wall_faces,"wrong number of mesh faces")
        summary = []
        for folder,meta,records,points,samples in results:
            require(next(records,None) is None,f"extra surface samples in {folder}")
            require(samples is None or next(samples,None) is None, f"extra volume samples in {folder}")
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
    p.add_argument("--check-volume",action="store_true",help="also compare each wall Cp with fields.bin")
    p.add_argument("runs",type=Path,nargs="+",help="converged runs sharing the exact grid and case")
    args = p.parse_args()
    if args.out.exists() or args.out.suffix.lower()!=".csv":
        p.error("choose a new CSV file")
    try:
        results = audit(args.grid,walls.read(args.case.parent,args.case.name),args.runs,args.check_volume)
        args.out.parent.mkdir(parents=True,exist_ok=True)
        save(args.out,results)
        failed = sum(not r["passed"] for r in results)
        print(f"{len(results)} wall and total checks, {failed} outside tolerance")
        return int(failed>0)
    except (OSError,ValueError,KeyError,ArithmeticError,IndexError,TypeError,csv.Error) as e:
        p.error(str(e))


if __name__=="__main__":
    sys.exit(main())
