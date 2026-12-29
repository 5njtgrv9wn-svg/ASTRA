#!/usr/bin/env python3
"""Bound the Jacobian on each trilinear PLOT3D cell using exact integer signs."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
import csv
import math
from pathlib import Path
import struct

if __package__:
    from .memory import read_grid, require
    from .steady import digest
else:
    from memory import read_grid, require
    from steady import digest


def integers(points):
    """Convert finite binary64 coordinates to integers on a common dyadic lattice."""
    ratios = [v.as_integer_ratio() for xyz in points for v in xyz]
    bits = max(d for n,d in ratios).bit_length()
    scaled = (n << (bits-d.bit_length()) for n,d in ratios)
    return list(zip(scaled,scaled,scaled)),bits-1


def shift(points, n):
    return [(x<<n,y<<n,z<<n) for x,y,z in points] if n else points


def sub(x,y):
    return x[0]-y[0],x[1]-y[1],x[2]-y[2]


# Tensor-product indices in base 3, with u fastest.
CORNERS = tuple(i+3*j+9*k for k in (0,2) for j in (0,2) for i in (0,2))
WEIGHTS = tuple(8 >> ((i==1)+(j==1)+(k==1)) for k in range(3) for j in range(3) for i in range(3))


def determinant_net(p):
    """Return 8 times the 27 Bernstein coefficients, in lattice volume units.

    Node order is u + 2*v + 4*w. The u derivative uses bilinear weights
    in v,w. Similarly for v and w. Each triple product contributes to the
    coefficient whose index is the sum of its three weight indices.
    """
    du = [sub(p[i+1],p[i]) for i in (0,2,4,6)]
    dv = [sub(p[i+2],p[i]) for i in (0,1,4,5)]
    dw = [sub(p[i+4],p[i]) for i in (0,1,2,3)]
    (ax,ay,az),(bx,by,bz),(cx,cy,cz),(dx,dy,dz) = dw
    a = [0]*27
    for u,(x,y,z) in zip((0,3,9,12),du):
        for v,(r,s,t) in zip((0,1,9,10),dv):
            k = u+v
            X,Y,Z = y*t-z*s,z*r-x*t,x*s-y*r
            a[k] += X*ax+Y*ay+Z*az
            a[k+1] += X*bx+Y*by+Z*bz
            a[k+3] += X*cx+Y*cy+Z*cz
            a[k+4] += X*dx+Y*dy+Z*dz
    return [x*y for x,y in zip(a,WEIGHTS)]


def split(net,stride):
    """Midpoint subdivision along one axis. Each child is scaled by 4."""
    left,right = [0]*27,[0]*27
    for k in range(27):
        if k//stride % 3:
            continue
        a,b,c = net[k],net[k+stride],net[k+2*stride]
        left[k] = 4*a
        left[k+stride] = 2*(a+b)
        left[k+2*stride] = right[k] = a+2*b+c
        right[k+stride] = 2*(b+c)
        right[k+2*stride] = 4*c
    return left,right


def classify(net,limit,depth=0):
    """Return category, deepest split and lower bound scaled by 64**limit."""
    lower = min(net)
    if lower > 0:
        return "positive",depth,lower << (6*(limit-depth))
    if any(net[i] <= 0 for i in CORNERS):
        return "nonpositive",depth,None
    if depth == limit:
        return "unresolved",depth,None
    best,level = None,depth
    status = "positive"
    for x in split(net,1):
        for y in split(x,3):
            for child in split(y,9):
                kind,d,v = classify(child,limit,depth+1)
                level = max(d,level)
                if kind == "nonpositive":
                    return kind,level,None
                if kind == "unresolved":
                    status = kind
                elif best is None or v < best:
                    best = v
    return status,level,best if status == "positive" else None


def plane(stream,start,dims,k):
    nx,ny,nz = dims
    size = nx*ny
    axes = []
    for axis in range(3):
        stream.seek(start+8*size*(axis*nz+k))
        axes.append(struct.unpack(f"<{size}d",stream.read(size*8)))
    return integers(zip(*axes))


def scan(job):
    path,start,block,dims,first,last,limit = job
    nx,ny,nz = dims
    result = dict(block=block,cells=0,subdivided=0,max_depth=0,nonpositive=0,unresolved=0,
                  min_bound_over_mean=None,minimum_cell="",first_nonpositive="",first_unresolved="")
    with path.open("rb") as stream:
        a,m = plane(stream,start,dims,first)
        for k in range(first,last):
            b,n = plane(stream,start,dims,k+1)
            p,q = shift(a,max(n-m,0)),shift(b,max(m-n,0))
            for j in range(ny-1):
                for i in range(nx-1):
                    f = i+nx*j
                    h = f+nx
                    net = determinant_net((p[f],p[f+1],p[h],p[h+1],q[f],q[f+1],q[h],q[h+1]))
                    lower = min(net)
                    if lower <= 0:
                        status,d,bound = classify(net,limit)
                        result["max_depth"] = max(result["max_depth"],d)
                        result["subdivided"] += int(d>0)
                        if status != "positive":
                            result[status] += 1
                            if not result["first_"+status]:
                                result["first_"+status] = f"{i+1} {j+1} {k+1}"
                            continue
                        lower,denominator = bound,sum(net) << (6*limit)
                    else:
                        denominator = sum(net)
                    # The mean of the determinant equals the mean of its coefficients.
                    ratio = 27*lower/denominator
                    if result["min_bound_over_mean"] is None or ratio < result["min_bound_over_mean"]:
                        result["min_bound_over_mean"] = ratio
                        result["minimum_cell"] = f"{i+1} {j+1} {k+1}"
            a,m = b,n
    result["cells"] = (nx-1)*(ny-1)*(last-first)
    return result


def combine(rows):
    out = dict(rows[0])
    for row in rows[1:]:
        require(out["block"] == row["block"],"different blocks")
        for key in ("cells","subdivided","nonpositive","unresolved"):
            out[key] += row[key]
        out["max_depth"] = max(out["max_depth"],row["max_depth"])
        for key in ("first_nonpositive","first_unresolved"):
            out[key] = out[key] or row[key]
        ratio = row["min_bound_over_mean"]
        if ratio is not None and (out["min_bound_over_mean"] is None or ratio < out["min_bound_over_mean"]):
            out["min_bound_over_mean"],out["minimum_cell"] = ratio,row["minimum_cell"]
    return out


def check_grid(label,grid,limit,pool):
    g = read_grid(grid)
    require(g.cells and not g.two_d, "expected a three-dimensional grid")
    path = grid/"grid.x"
    sha = digest(path)
    tasks = []
    offset = 4+12*len(g.cells)
    for block,(ni,nj,nk) in enumerate(g.cells,1):
        dims = ni+1,nj+1,nk+1
        step = max(1,80000//(ni*nj))
        for first in range(0,nk,step):
            tasks.append((path,offset,block,dims,first,min(nk,first+step),limit))
        offset += 24*math.prod(dims)
    parts = [[] for _ in g.cells]
    run = map if pool is None else pool.map
    for row in run(scan,tasks):
        parts[row["block"]-1].append(row)
    records = [dict(mesh=label,sha256=sha,**combine(group)) for group in parts]
    require(all(r["cells"] == math.prod(b) for r,b in zip(records,g.cells)), "incomplete scan")
    require(digest(path) == sha, "grid changed during scan")
    print(label, *(f"{key}={sum(r[key] for r in records)}"
                   for key in ("cells","subdivided","nonpositive","unresolved")),flush=True)
    return records


def aircraft(root,trials=None):
    data = [(k,root/"grids/crm_wbt"/k) for k in ("coarse","medium","fine")]
    data.append(("display",root/"grids/crm_wbt_display/display"))
    if trials:
        data.extend((name,trials/name/"crm_wbt/coarse") for name in ("low","high10"))
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_mutually_exclusive_group(required=True)
    s.add_argument("--grid",type=Path,help="single 3D ASTRA grid directory")
    s.add_argument("--archive",type=Path,help="root holding the four CRM wing-body-tail grids")
    p.add_argument("--trials",type=Path,help="additional tail spacing root with low and high10")
    p.add_argument("--workers",type=int,default=1,help="number of processes, default 1")
    p.add_argument("--depth",type=int,choices=range(7),default=3,help="maximum midpoint subdivisions")
    p.add_argument("--out",type=Path,required=True,help="new per-block CSV file")
    a = p.parse_args()
    try:
        require(not a.out.exists() and not a.out.is_symlink(), "choose a new output file")
        require(a.workers > 0 and not (a.grid and a.trials), "use positive workers and --trials with --archive")
        work = [(a.grid.name,a.grid)] if a.grid else aircraft(a.archive,a.trials)
        results = []
        with (ProcessPoolExecutor(a.workers) if a.workers > 1 else nullcontext()) as pool:
            for name,grid in work:
                results.extend(check_grid(name,grid,a.depth,pool))
        with a.out.open("x",encoding="utf-8",newline="") as f:
            w = csv.DictWriter(f,list(results[0]),lineterminator="\n")
            w.writeheader()
            w.writerows(results)
        return 1 if any(r["nonpositive"] or r["unresolved"] for r in results) else 0
    except (OSError,ValueError,ArithmeticError,struct.error) as e:
        p.error(str(e))


if __name__ == "__main__":
    raise SystemExit(main())
