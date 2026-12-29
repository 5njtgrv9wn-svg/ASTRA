#!/usr/bin/env python3
"""Compare the coarse CRM tail spacing variants in docs/wall-spacing.md."""
import argparse
from collections import Counter
from contextlib import ExitStack
import csv
import math
from pathlib import Path
import struct
from typing import NamedTuple, Optional

if __package__:
    from . import crm_spacing, wall_loads, walls
    from .steady import digest, residual_audit
    from .memory import read_grid, require
    from .wall_geometry import face_metrics
else:
    import crm_spacing, wall_loads, walls
    from steady import digest, residual_audit
    from memory import read_grid, require
    from wall_geometry import face_metrics

# RIM0 is a generator input, not the length of an edge on the fitted surface.
SETTINGS = {"base": .005, "low": .00375, "high": .00625, "low10": .0045, "high10": .0055}


def movement(ref, trial, cells):
    """Compare corresponding PLOT3D vertices. Count copies on joined blocks separately."""
    moved, count, largest = [], 0, 0.
    with ref.open("rb") as a, trial.open("rb") as b:
        size = 4 + 12*len(cells)
        header = a.read(size)
        require(len(header) == size and header == b.read(size), "different block layouts")
        for block,dims in enumerate(cells,1):
            n = math.prod(v+1 for v in dims)
            base, new = a.read(24*n), b.read(24*n)
            require(len(base) == len(new) == 24*n, "short PLOT3D file")
            if base == new:
                continue
            def coordinate(data, axis, j):
                return struct.unpack_from("<d", data, 8*(axis*n+j))[0]
            changed = 0
            for j in range(n):
                offsets = [coordinate(new,t,j)-coordinate(base,t,j) for t in range(3)]
                if any(offsets):
                    changed += 1
                    length = math.hypot(*offsets)
                    require(math.isfinite(length), "nonfinite movement")
                    largest = max(largest,length)
            if changed:
                moved.append(block)
                count += changed
        require(not a.read(1) and not b.read(1), "extra PLOT3D data")
    return " ".join(map(str,moved)), count, largest


def rim(tail, cap):
    """Compare the two spanwise edges on either side of the shared rim."""
    a,_,(k,m),side = tail
    b,_,(l,u),side2 = cap
    require(side == side2 == "j−" and m == u and k > 0 and l > 0
            and len(a) == (k+1)*(m+1) and len(b) == (l+1)*(m+1), "wrong tail wall layout")
    common = a[k::k+1]
    require(common == b[::l+1], "disconnected tail and cap")
    x = [p[0] for p in common]
    lo, hi = min(x), max(x)
    require(lo < hi, "missing rim chord")
    widths, jumps = [], []
    for j,p in enumerate(common):
        width = math.dist(p,a[j*(k+1)+k-1])
        tip = math.dist(p,b[j*(l+1)+1])
        require(min(width,tip) > 0 and math.isfinite(width+tip), "invalid spanwise edge")
        widths.append(width)
        jumps.append(max(width/tip,tip/width))
    i = x.index(lo)
    return widths[i], jumps[i], max(v for s,v in zip(x,jumps) if (s-lo)/(hi-lo) <= .05)


def wall_movement(original, trial):
    """Count copies by patch, just as the mesher writes the boundary list."""
    require(len(original) == len(trial), "different numbers of wall patches")
    groups = {"tail":[],"fuselage":[],"other":[]}
    for left,right in zip(original,trial):
        b,name,(a,_,size,side) = left
        c,label,(d,_,shape,face) = right
        require((b,name,size,side,len(a)) == (c,label,shape,face,len(d)),
                "wall patches are not in the same order")
        values = groups[name if name in groups else "other"]
        values.extend(math.dist(before,after) for before,after in zip(a,d))
    result = {}
    for kind,values in groups.items():
        require(values and all(map(math.isfinite,values)), "missing or invalid "+kind+" data")
        result[kind+"_wall_nodes"] = len(values)
        result[kind+"_wall_moved"] = sum(v > 0 for v in values)
        result[kind+"_wall_max_motion"] = max(values)
    return result


class Match(NamedTuple):
    area: float
    wall_moved: bool
    difference: Optional[float]
    cell: tuple


def match_cell(first, second, corners, delta, address):
    """Exclude a pressure comparison if any vertex of the first-layer cell moved."""
    wall, outer = (tuple(plane[t] for t in corners) for plane in first)
    area,_ = face_metrics(wall,outer)
    moved = wall != tuple(second[0][t] for t in corners)
    fixed = not moved and outer == tuple(second[1][t] for t in corners)
    return Match(area,moved,delta if fixed else None,address)


def pressure_statistics(name, region, rows):
    require(rows, "empty wall region "+region)
    fixed = [r for r in rows if r.difference is not None]
    moved = sum(r.wall_moved for r in rows)
    area = math.fsum(r.area for r in fixed)
    result = dict(variant=name, region=region, faces=len(rows), moved_wall=moved,
                  moved_interior_only=len(rows)-moved-len(fixed), fixed_faces=len(fixed),
                  fixed_area_fraction=area/math.fsum(r.area for r in rows))
    bias = rms = change = cell = None
    if fixed:
        bias = math.fsum(r.area*r.difference for r in fixed)/area
        rms = math.sqrt(math.fsum(r.area*r.difference**2 for r in fixed)/area)
        peak = max(fixed, key=lambda r:abs(r.difference))
        change = abs(peak.difference)
        cell = " ".join(map(str,peak.cell))
    return dict(**result, cp_bias=bias, cp_rms=rms, cp_max_abs=change, cp_max_cell=cell)


def matched_pressure(name, base, trial, case):
    """Use the binary volume pressure before surface CSV rounding. Require identical maps."""
    paths = [folder/"crm_wbt/coarse" for folder in (base,trial)]
    g = read_grid(paths[0])
    require(g.cells == read_grid(paths[1]).cells and
            (paths[0]/"grid.nmf").read_bytes() == (paths[1]/"grid.nmf").read_bytes(),
            "pressure comparison requires the same cell numbering")
    regions = {k:[] for k in ("all","fuselage","aft_body","wing","wing_tip","tail","tail_tip")}
    with ExitStack() as stack:
        planes = [walls.wall_patches(p,g,walls.read(p,"grid.json"),stack) for p in paths]
        cp = [wall_loads.volume_samples(folder/"flow",g,case,stack) for folder in (base,trial)]
        for idx,(a,b) in enumerate(zip(*planes)):
            block,kind,(w,q,(n,m),side) = a
            require(a[:2] == b[:2] and a[2][2:] == b[2][2:], "wall layout mismatch")
            normal = "ijk".index(side[0])
            first = list(walls.first_cell(g,idx))
            for j in range(m):
                for i in range(n):
                    k = i+j*(n+1)
                    corners = (k,k+1,k+n+1,k+n+2)
                    loc = first.copy()
                    loc[(normal+1)%3] += i
                    loc[(normal+2)%3] += j
                    before,after = (next(seq,None) for seq in cp)
                    require(None not in (before,after), "missing pressure data")
                    row = match_cell((w,q),b[2][:2],corners,after-before,(block+1,*loc))
                    regions["all"].append(row)
                    regions[kind].append(row)
                    if kind == "fuselage" and block == 16:
                        regions["aft_body"].append(row)
        require(len(regions["all"]) == g.wall_faces and all(next(seq,None) is None for seq in cp),
                "pressure count differs from wall count")
    return [pressure_statistics(name,kind,rows) for kind,rows in regions.items()]


def mesh(name, ref, grid):
    g = read_grid(grid)
    info = walls.read(grid,"grid.json")
    check = info["checks"]
    require(info["pass"] is True and info["case"] == "crm_wbt" and info["level"] == "coarse"
            and len(g.cells) == 18 and info["cells_total"] == 2462784
            and info["first_cell_target"] == 1.06e-5 and not any(c.get("excused") for c in check.values()),
            "expected a checked coarse CRM tail grid without exceptions")
    require((grid/"grid.nmf").read_bytes() == (ref/"grid.nmf").read_bytes(), "different maps")
    blocks,count,dist = movement(ref/"grid.x",grid/"grid.x",g.cells)
    require((count == 0) == (name == "base"), "inconsistent reference or unchanged trial mesh")
    with ExitStack() as stack:
        before = list(walls.wall_patches(ref,g,walls.read(ref,"grid.json"),stack))
        after = list(walls.wall_patches(grid,g,info,stack))
        require(len(before) == len(after) == len(g.walls), "missing wall patches")
        motion = wall_movement(before,after)
        parts = {kind: data for b,kind,data in after if b == 16}
    width,jump,front = rim(parts["tail"],parts["tail_tip"])
    return dict(variant=name, rim0=SETTINGS[name], mesh_sha256=digest(grid/"grid.x"),
                cells=info["cells_total"], moved_blocks=blocks, moved_nodes=count, max_motion=dist,
                min_angle_near_wall=check["angle_near_wall"]["worst"]["value"],
                min_angle_elsewhere=check["angle_elsewhere"]["worst"]["value"],
                min_height=info["first_cell_height"], max_height=info["first_cell_height_max"],
                max_growth_near_wall=info["largest_growth_ratio"],
                max_growth_all=info["largest_growth_ratio_all_layers"]["value"],
                nose_end_width=width, nose_jump=jump, front_rim_max=front, **motion)


def convergence(status, total, history):
    require(status["status"] == "converged" and status["case"] == "crm_wbt"
            and status["device"] == "gpu" and status["precision"] == "single"
            and status["equations"] == "compressible" and status["flux"] == "roe"
            and status["turbulence"] == "SSTm" and status["sst_a1"] == .355
            and status["limiter"] == "van_albada" and not status.get("qcr")
            and abs(total["cl"]-.5) < .001, "expected a converged fixed-lift SSTm run")
    require(len(history) == status["iterations"] >= 1000 and
            all(int(row["iter"]) == i and all(math.isfinite(float(v)) for v in row.values())
                for i,row in enumerate(history,1)), "invalid iteration history")
    require(all(abs(float(history[-1][k])-total[k]) <= 1e-7 for k in ("cl","cd","cm")),
            "loads differ from last history row")
    residual_audit("crm_wbt",status,history)
    def span(k):
        values = [float(r[k]) for r in history[-1000:]]
        return max(values) - min(values)
    cl,cd = span("cl"),span("cd")
    require(cl < .001 and cd < .00005, "unsteady forces over final 1000 iterations")
    return cl,cd


def balance(name,grid,run,case):
    """Integrate the pitch moment from pressure with the solver's sign and moment centre."""
    g = read_grid(grid)
    info = walls.read(grid,"grid.json")
    forces = walls.read(run,"forces.json")
    ref = case["reference"]
    x0,_,z0 = ref["moment_center"]
    scale = ref["area"]*ref["chord"]
    groups = {"fuselage":("fuselage",),"wing":("wing","wing_tip"),"tail":("tail","tail_tip")}
    parts = {key:[] for keys in groups.values() for key in keys}
    require(set(parts) == set(forces["walls"]) and scale > 0, "unexpected aircraft components")
    with ExitStack() as stack:
        cp = wall_loads.volume_samples(run,g,case,stack)
        for _,kind,(wall,inner,(n,m),side) in walls.wall_patches(grid,g,info,stack):
            require(side in ("j−","k−"), "expected a low-index aircraft wall")
            for j in range(m):
                for i in range(n):
                    k = i+j*(n+1)
                    corners = (k,k+1,k+n+1,k+n+2)
                    quad = [wall[t] for t in corners]
                    _,(x,_,z) = face_metrics(quad,[inner[t] for t in corners])
                    # At a low-index wall the area vector points into the fluid.
                    sx,_,sz = crm_spacing.vector(*quad)
                    value = next(cp,None)
                    require(value is not None, "missing pressure value")
                    parts[kind].append(value*((x-x0)*sz-(z-z0)*sx)/scale)
        require(next(cp,None) is None and sum(map(len,parts.values())) == g.wall_faces,
                "wrong pressure count")
    rows = []
    keys = ("cl","cd","cd_pressure","cd_friction","cm")
    for region,walls_in_group in [*groups.items(),("total",tuple(parts))]:
        q = {k:math.fsum(forces["walls"][w][k] for w in walls_in_group) for k in keys}
        if region == "total":
            require(all(abs(q[k]-forces["total"][k]) <= wall_loads.SUM_TOL for k in keys),
                    "sum of components differs from reported loads")
            q = {k:forces["total"][k] for k in keys}
        moment = math.fsum(v for w in walls_in_group for v in parts[w])
        rows.append(dict(variant=name,region=region,**q,cm_pressure=moment,cm_remainder=q["cm"]-moment))
    return rows


def solution(name,grid,run,case):
    status = walls.read(run,"status.json")
    forces = walls.read(run,"forces.json")
    total,loads = forces["total"],forces["walls"]
    with (run/"history.csv").open(newline="") as f:
        history = list(csv.DictReader(f))
    cl,cd = convergence(status,total,history)
    drag = [float(r["cd"]) for r in history[-1000:]]
    moment = [float(r["cm"]) for r in history[-1000:]]
    audit = wall_loads.audit(grid,case,[run],check_volume=True)
    require(len(audit) == 6 and all(r["passed"] for r in audit), "wall pressure check failed")
    regions = {r["region"]: r for r in crm_spacing.measure(grid,run)}
    with (run/"surface.csv").open(newline="") as f:
        reverse = Counter(r["wall_name"] for r in csv.DictReader(f) if float(r["cf"]) < 0)
    return dict(variant=name, rim0=SETTINGS[name], status=status["status"], iterations=status["iterations"],
                cl_range=cl, cd_range=cd, cd_min=min(drag), cd_max=max(drag),
                cd_mean=math.fsum(drag)/len(drag), cm_min=min(moment), cm_max=max(moment),
                cm_mean=math.fsum(moment)/len(moment),
                cl=total["cl"], cd=total["cd"], cdp=total["cd_pressure"],
                cdf=total["cd_friction"], cm=total["cm"], alpha=status["alpha_deg"],
                body_cd=loads["fuselage"]["cd"], tail_cd=loads["tail"]["cd"]+loads["tail_tip"]["cd"],
                tail_tip_cd=loads["tail_tip"]["cd"], yplus_front=regions["tail_front"]["yplus_max"],
                yplus_body=regions["fuselage"]["yplus_max"], negative_cf_faces=sum(reverse.values()),
                reverse_body=reverse["fuselage"], reverse_tail=reverse["tail"]+reverse["tail_tip"],
                cp_gap=max(r["cp_max_abs"] for r in audit),
                pressure_drag_gap=max(abs(r["difference"]) for r in audit),
                history_sha256=digest(run/"history.csv"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, help="directory containing base and the trial directories")
    p.add_argument("--out", type=Path, required=True, help="new directory for the four CSV files")
    p.add_argument("--variants", nargs="+", default=["low","high10"],
                   choices=[k for k in SETTINGS if k != "base"], help="trials after base")
    a = p.parse_args()
    try:
        require(not a.out.exists() and not a.out.is_symlink(), "choose a new output folder")
        require(len(set(a.variants)) == len(a.variants), "duplicate variant")
        case = walls.read(Path(__file__).resolve().parents[1]/"cases","crm_wbt.json")
        meshes,flows,pressures,loads = [],[],[],[]
        ref = a.root/"base/crm_wbt/coarse"
        for name in ["base"] + a.variants:
            grid = a.root/name/"crm_wbt/coarse"
            row = mesh(name,ref,grid)
            require(all(r["mesh_sha256"] != row["mesh_sha256"] for r in meshes), "duplicate mesh")
            meshes.append(row)
            result = solution(name,grid,a.root/name/"flow",case)
            flows.append(result)
            for key in ("cd","cdp","cdf","body_cd","tail_cd","tail_tip_cd"):
                result[key+"_counts_vs_base"] = (result[key]-flows[0][key])*1e4
            if name != "base":
                pressures.extend(matched_pressure(name,a.root/"base",a.root/name,case))
            loads.extend(balance(name,grid,a.root/name/"flow",case))
            print(name, result["iterations"], "steps, CD change %.5f counts" % result["cd_counts_vs_base"])
        a.out.mkdir(parents=True)
        wall_loads.save(a.out/"tail_mesh.csv",meshes)
        wall_loads.save(a.out/"tail_flow.csv",flows)
        wall_loads.save(a.out/"tail_pressure.csv",pressures)
        wall_loads.save(a.out/"tail_balance.csv",loads)
    except (ArithmeticError, OSError, ValueError, TypeError, IndexError, KeyError, csv.Error, struct.error) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
