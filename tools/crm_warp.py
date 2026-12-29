#!/usr/bin/env python3
"""Locate CRM wall faces whose projected triangle orientation depends on the diagonal."""
import argparse
from contextlib import ExitStack
import csv
import math
from pathlib import Path
import struct

if __package__:
    from . import hex_jacobian as jac, walls
    from .crm_spacing import cross, dot
    from .memory import read_grid, require
else:
    import hex_jacobian as jac
    import walls
    from crm_spacing import cross, dot
    from memory import read_grid, require


def projection(quad):
    """Exact integer sign tests. Input nodes are A, B, C, D in index order."""
    a,b,c,d = quad
    n = cross(jac.sub(d,a),jac.sub(c,b))
    n2 = dot(n,n)
    require(n2 > 0, "degenerate diagonal area")
    ring = (a,b,d,c)
    dots,cosines = [],[]
    for i,p in enumerate(ring):
        t = cross(jac.sub(ring[(i+1)%4],p),jac.sub(ring[i-1],p))
        t2 = dot(t,t)
        require(t2 > 0, "collapsed face corner")
        v = dot(n,t)
        dots.append(v)
        cosines.append((-1 if v < 0 else 1)*math.sqrt((v*v)/(n2*t2)))
    # The A-D split has triangles at B and C. The B-C split has them at A and D.
    ad = min(dots[1],dots[3])
    bc = min(dots[0],dots[2])
    require(dots[0]+dots[2] == dots[1]+dots[3] == n2, "inconsistent signed areas")
    return min(cosines),ad/n2,bc/n2,ad <= 0,bc <= 0


def scan(level,grid):
    g = read_grid(grid)
    meta = walls.read(grid,"grid.json")
    require(meta["case"] in ("crm_wbt","crm_wbt_display") and meta["pass"] is True,
            "expected a checked CRM wing-body-tail grid")
    records = {}
    ordinal = 0
    with ExitStack() as stack:
        for idx,(block,kind,(wall,outer,(n,m),side)) in enumerate(walls.wall_patches(grid,g,meta,stack)):
            require(side in ("k−","j−"), "unexpected CRM wall orientation")
            points,bits = jac.integers(wall)
            first = list(walls.first_cell(g,idx))
            axis = "ijk".index(side[0])
            for j in range(m):
                for i in range(n):
                    ordinal += 1
                    f = i+j*(n+1)
                    corners = (f,f+1,f+n+1,f+n+2)
                    quad = [points[t] for t in corners]
                    cosine,ad,bc,bad_ad,bad_bc = projection(quad)
                    a,b,c,d = [wall[t] for t in corners]
                    area = math.hypot(*cross(jac.sub(d,a),jac.sub(c,b)))/2
                    require(math.isfinite(area) and area > 0, "invalid wall area")
                    for group in ("all",kind):
                        if group not in records:
                            records[group] = dict(mesh=level,region=group,faces=0,area=0.,
                                ad_flagged=0,bc_flagged=0,both_flagged=0,flagged_area=0.,min_cosine=2.)
                        row = records[group]
                        row["faces"] += 1
                        row["area"] += area
                        row["ad_flagged"] += int(bad_ad)
                        row["bc_flagged"] += int(bad_bc)
                        row["both_flagged"] += int(bad_ad and bad_bc)
                        if bad_ad or bad_bc:
                            row["flagged_area"] += area
                        if row["min_cosine"] <= cosine:
                            continue
                        loc = first.copy()
                        loc[(axis+1)%3] += i
                        loc[(axis+2)%3] += j
                        inner,z = jac.integers([outer[t] for t in corners])
                        cell = jac.shift(quad,max(0,z-bits)) + jac.shift(inner,max(0,bits-z))
                        net = jac.determinant_net(cell)
                        state,_,lower = jac.classify(net,3)
                        ratio = 27*lower/(sum(net)<<18) if state=="positive" else None
                        row.update(min_cosine=cosine,tilt_deg=math.degrees(math.acos(cosine)),
                                   ordinal=ordinal,block=block+1,i=loc[0],j=loc[1],k=loc[2],side=side[0]+"-",
                                   worst_face_area=area,ad_min_fraction=ad,bc_min_fraction=bc,
                                   cell_status=state,cell_bound_over_mean=ratio)
    require(ordinal == g.wall_faces and len(records) == 6, "unexpected wall count")
    return list(records.values())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_mutually_exclusive_group(required=True)
    s.add_argument("--grid",type=Path,help="one checked CRM grid folder")
    s.add_argument("--archive",type=Path,help="root with the four CRM grids")
    p.add_argument("--trials",type=Path,help="extra root with the low and high10 grid folders")
    p.add_argument("--out",type=Path,required=True,help="new summary CSV")
    a = p.parse_args()
    try:
        require(not (a.grid and a.trials), "use --trials with --archive")
        require(not a.out.exists() and not a.out.is_symlink(), "choose a new file")
        work = [(a.grid.name,a.grid)] if a.grid else jac.aircraft(a.archive,a.trials)
        rows = []
        for name,grid in work:
            results = scan(name,grid)
            row = results[0]
            print(name,row["faces"],"faces, A-D flagged",row["ad_flagged"],
                  "B-C flagged",row["bc_flagged"],"both",row["both_flagged"])
            rows.extend(results)
        with a.out.open("x",encoding="utf-8",newline="") as f:
            writer = csv.DictWriter(f,list(rows[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        return 1 if any(r["both_flagged"] or r["cell_status"] != "positive" for r in rows) else 0
    except (OSError,ValueError,KeyError,IndexError,TypeError,ArithmeticError,struct.error,csv.Error) as e:
        p.error(str(e))


if __name__ == "__main__":
    raise SystemExit(main())
