#!/usr/bin/env python3
"""Check wall curvature, first-layer geometry, metric closure and y+ on the CRM."""
import argparse
from contextlib import ExitStack
import csv
import math
from pathlib import Path
import struct
from typing import NamedTuple

if __package__:
    from . import crm_loads, walls
    from .memory import read_grid, require
    from .wall_geometry import face_metrics
else:
    import crm_loads, walls
    from memory import read_grid, require
    from wall_geometry import face_metrics


class Sample(NamedTuple):
    area: float
    height: float
    tilt: float
    closure: float
    rounded: float
    turn: float
    yplus: float
    cell: tuple


def minus(b,a):
    return (b[0]-a[0],b[1]-a[1],b[2]-a[2])


def cross(u,v):
    x,y,z = u
    a,b,c = v
    return (y*c-z*b,z*a-x*c,x*b-y*a)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def angle(u,v):
    require(math.hypot(*u)>0 and math.hypot(*v)>0,"zero length in angle")
    return math.degrees(math.atan2(math.hypot(*cross(u,v)),dot(u,v)))


def turns(wall,n,m):
    """Largest step in line direction at a vertex, within this patch only."""
    for k,p in enumerate(wall):
        u,v = k%(n+1),k//(n+1)
        turn = 0.
        for i,end,jump in ((u,n,1),(v,m,n+1)):
            if 0<i<end:
                turn = max(turn,angle(minus(p,wall[k-jump]),minus(wall[k+jump],p)))
        yield turn


def chord(wall,n,m):
    """Tail j-min wall with n span edges (k) and m chordwise edges (i)."""
    result = [0.]*len(wall)
    for j in range(n+1):
        x = [v[0] for v in wall[j::n+1]]
        lower,upper = min(x),max(x)
        require(len(x)==m+1 and lower<upper,"missing tail chord")
        result[j::n+1] = [(a-lower)/(upper-lower) for a in x]
    return result


def vector(a,b,c,d):
    return tuple(.5*x for x in cross(minus(d,a),minus(c,b)))


def closure(vectors):
    # Each pair points along the positive local coordinate. Subtract low from high.
    total = (math.fsum((-a,b,-c,d,-e,f)) for a,b,c,d,e,f in zip(*vectors))
    return math.hypot(*total)/math.fsum(math.hypot(*s) for s in vectors)


def layer(wall,inside):
    """All CRM WALL patches are on low-index faces."""
    a,b,c,d = wall
    e,f,g,h = inside
    normal = vector(a,b,c,d)
    vectors = (normal,vector(e,f,g,h),vector(a,c,e,g),vector(b,d,f,h),
               vector(a,e,b,f),vector(c,g,d,h))
    single = [struct.unpack("<3f",struct.pack("<3f",*v)) for v in vectors]
    delta = tuple(math.fsum(y-x for x,y in zip(lo,hi))/4
                  for lo,hi in zip(zip(*wall),zip(*inside)))
    area = math.hypot(*normal)
    require(area>0 and dot(normal,delta)>0,"invalid wall or inverted first layer")
    return (area,dot(normal,delta)/area,angle(normal,delta),closure(vectors),closure(single))


def summary(level,group,rows,target):
    require(rows,"empty region "+group)
    area = math.fsum(r.area for r in rows)
    yhigh = math.fsum(r.area for r in rows if r.yplus>1)/area
    outside = math.fsum(r.area for r in rows if not .9*target<=r.height<=1.1*target)/area
    result = dict(mesh=level,region=group,faces=len(rows),area=area,target=target,
                  height_min=min(r.height for r in rows),outside_band_area_fraction=outside,
                  outside_band_faces=sum(not .9*target<=r.height<=1.1*target for r in rows),
                  yplus_above_1_faces=sum(r.yplus>1 for r in rows),
                  yplus_above_1_area_fraction=yhigh,closure_max=max(r.closure for r in rows),
                  rounded_closure_max=max(r.rounded for r in rows))
    for name in ("height","turn","tilt","yplus"):
        a = sorted(getattr(r,name) for r in rows)
        result[name+"_p95"] = a[math.ceil(.95*len(a))-1]
        result[name+"_max"] = a[-1]
        peak = next(r for r in rows if getattr(r,name)==a[-1])
        result[name+"_max_cell"] = " ".join(map(str,peak.cell))
    return result


def measure(grid,run):
    g = read_grid(grid)
    info = walls.read(grid,"grid.json")
    target = info["first_cell_target"]
    require(info["pass"] is True and len(g.cells)==18 and not g.two_d and
            info["case"] in ("crm_wbt","crm_wbt_display") and target>0 and
            len(info["walls"])==len(g.walls),"expected a checked CRM wing-body-tail mesh")
    regions = {k:[] for k in ("all","fuselage","aft_body","tail","tail_front","tail_tip","wing","wing_tip")}
    with ExitStack() as stack:
        meta,records,_ = walls.solution(run,g.cells,stack)
        require(meta["status"]=="converged" and meta["case"]=="crm_wbt" and
                meta["turbulence"]=="SSTm" and meta["sst_a1"]==.355 and
                meta["limiter"]=="van_albada" and abs(meta["cl"]-.5)<.001,
                "use a converged fixed-lift SSTm run with a1=0.355 and van Albada limiting")
        for idx,(block,name,patch) in enumerate(walls.wall_patches(grid,g,info,stack)):
            w,q,(n,m),side = patch
            report = info["walls"][idx]
            require(side in ("k−","j−") and name==report["name"] and
                    (name!="tail" or (side=="j−" and block==16)),
                    "unexpected CRM wall layout")
            normal = "ijk".index(side[0])
            first = list(walls.first_cell(g,idx))
            bend = list(turns(w,n,m))
            xc = chord(w,n,m) if name=="tail" else None
            heights = []
            for j in range(m):
                for i in range(n):
                    k = i+j*(n+1)
                    corners = (k,k+1,k+n+1,k+n+2)
                    lo,hi = ([plane[t] for t in corners] for plane in (w,q))
                    _,pos = face_metrics(lo,hi)
                    _,_,yp = walls.surface_sample(run.name,records,name,pos,len(regions["all"])+1)
                    loc = first.copy()
                    loc[(normal+1)%3] += i
                    loc[(normal+2)%3] += j
                    r = Sample(*layer(lo,hi),max(bend[t] for t in corners),yp,(block+1,*loc))
                    regions["all"].append(r)
                    regions[name].append(r)
                    if block==16 and name=="fuselage":
                        regions["aft_body"].append(r)
                    if xc is not None and sum(xc[t] for t in corners)/4<=.05:
                        regions["tail_front"].append(r)
                    heights.append(r.height)
            expected = (report["min"]["value"],report["mean"],report["max"]["value"])
            actual = (min(heights),math.fsum(heights)/len(heights),max(heights))
            require(all(math.isclose(x,y,rel_tol=2.e-8) for x,y in zip(expected,actual)),
                    f"height mismatch on patch {idx+1}")
        require(next(records,None) is None and len(regions["all"])==g.wall_faces,"wall count mismatch")
    return [summary(info["level"],name,rows,target) for name,rows in regions.items()]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--archive",type=Path,help="root containing grids and runs for all four sizes")
    source.add_argument("--grid",type=Path,help="one checked CRM mesh directory")
    p.add_argument("--run",type=Path,help="the SSTm solution for --grid")
    p.add_argument("--out",type=Path,required=True,help="new CSV file")
    args = p.parse_args()
    if bool(args.grid)!=bool(args.run):
        p.error("--grid and --run must be supplied together")
    if args.out.exists() or args.out.is_symlink():
        p.error("choose a new output file")
    try:
        if args.grid:
            rows = measure(args.grid,args.run)
        else:
            paths = [Path(r["run"]) for r in crm_loads.manifest() if r["turbulence"]=="SSTm"
                     and float(r["sst_a1"])==.355]
            require([p.parent.name for p in paths]==list(crm_loads.LEVELS),"unexpected SSTm sequence")
            rows = []
            for path in paths:
                rows.extend(measure(args.archive/"grids"/path.parent,args.archive/"runs"/path))
        args.out.parent.mkdir(parents=True,exist_ok=True)
        with args.out.open("x",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print("Checked",sum(r["faces"] for r in rows if r["region"]=="all"),"wall samples")
    except (ValueError,KeyError,IndexError,TypeError,ArithmeticError,OSError,struct.error,csv.Error) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
