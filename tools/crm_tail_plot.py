#!/usr/bin/env python3
"""Draw the tail row, drag and pitching moment intervals for the three coarse grids."""
import argparse
from contextlib import ExitStack
import csv
import math
from pathlib import Path
from xml.sax.saxutils import escape

if __package__:
    from . import crm_tail, walls
    from .memory import read_grid, require
    from .steady import digest
else:
    import crm_tail, walls
    from memory import read_grid, require
    from steady import digest

SERIES = (("low","−25%","#086e73"),("base","Default","#263f54"),("high10","+10%","#b34b19"))


def inputs(root, tables):
    def read(stem):
        with (tables/("tail_"+stem+".csv")).open(newline="") as f:
            rows = list(csv.DictReader(f))
        require(len(rows) == 3 and {r["variant"] for r in rows} == {v for v,_,_ in SERIES},
                "expected the base, low and high10 variants")
        return {r["variant"]:r for r in rows}

    meshes,flows = read("mesh"),read("flow")
    nodes,drag,moment = {},{},{}
    reference = float(flows["base"]["cd"])
    cm0 = float(flows["base"]["cm"])
    for key,_,_ in SERIES:
        mesh,flow = meshes[key],flows[key]
        require(float(mesh["rim0"]) == float(flow["rim0"]) == crm_tail.SETTINGS[key]
                and flow["status"] == "converged", "inconsistent settings or incomplete run")
        path = root/key/"crm_wbt/coarse"
        require(digest(path/"grid.x") == mesh["mesh_sha256"], "grid differs from table")
        g = read_grid(path)
        with ExitStack() as stack:
            parts = {kind: patch for b,kind,patch in
                     walls.wall_patches(path,g,walls.read(path,"grid.json"),stack) if b == 16}
        tail,cap = parts["tail"],parts["tail_tip"]
        require(tail[2] == (65,88) and cap[2] == (5,88), "expected the coarse grid layout")
        nodes[key] = tail[0]
        at_front = crm_tail.rim(tail,cap)[2]
        rear = math.dist(tail[0][64],tail[0][65])/math.dist(cap[0][0],cap[0][1])
        require(math.isclose(at_front,float(mesh["front_rim_max"])) and
                math.isclose(rear,float(mesh["max_growth_all"])), "rim statistics differ")
        lo,hi,cd = (float(flow[k]) for k in ("cd_min","cd_max","cd"))
        require(0 < lo <= hi and hi-lo < .00005 and lo-1e-9 <= cd <= hi+1e-9
                and math.isclose(hi-lo,float(flow["cd_range"]),abs_tol=1e-12)
                and abs((cd-reference)*1e4-float(flow["cd_counts_vs_base"])) < 1e-8,
                "inconsistent final drag or interval")
        drag[key] = tuple((v-reference)*1e4 for v in (lo,hi,cd))
        lo,hi,cm = (float(flow[k]) for k in ("cm_min","cm_max","cm"))
        require(lo <= float(flow["cm_mean"]) <= hi and lo-1e-9 <= cm <= hi+1e-9
                and all(map(math.isfinite,(lo,hi,cm))), "inconsistent moment interval")
        moment[key] = tuple((v-cm0)*1e4 for v in (lo,hi,cm))
    return nodes,drag,moment


def scale(intervals):
    numbers = [v for row in intervals.values() for v in row]
    low,high = min(numbers),max(numbers)
    step = 10**math.floor(math.log10(max(high-low,.001)/4))
    step *= next(v for v in (1,2,2.5,5,10) if (high-low)/(step*v) <= 5)
    first,last = math.floor(low/step),math.ceil(high/step)
    if first == last:
        first -= 1
        last += 1
    return [i*step for i in range(first,last+1)]


def render(nodes,drag,moment):
    ink,muted,line = "#183549","#486274","#d3e0e4"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1220 744" role="img" aria-labelledby="t d">',
           '<title id="t">Tail spacing, drag and pitching moment</title>',
           '<desc id="d">Plan view of the coarse grid. Colored lines locate the same row after '
           'redistribution. Intervals show changes in drag and pitch over the last 1000 iterations.</desc>',
           '<rect width="1220" height="744" fill="white"/>',
           '<g font-family="Arial, Helvetica, sans-serif">']
    def text(x,y,msg,size=18,color=ink,bold=False,anchor="start"):
        svg.append(f'<text x="{x:.2f}" y="{y}" font-size="{size}" font-weight="{700 if bold else 400}" '
                   f'fill="{color}" text-anchor="{anchor}">{escape(msg)}</text>')
    def path(points,color,width=1):
        xy = " ".join(f"{x:.2f},{y:.2f}" for x,y in points)
        svg.append(f'<polyline points="{xy}" fill="none" stroke="{color}" stroke-width="{width}"/>')
    def dot(x,y,color,r=5):
        svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}"/>')
    text(44,53,"Tail spacing, drag and pitching moment",35,bold=True)
    text(44,88,"NASA CRM    /    2,462,784 cells    /    Mach 0.85    /    Target lift 0.500    /    SSTm, a₁ = 0.355",20,muted)
    path([(44,112),(1175,112)],line)
    path([(567,140),(567,701)],line)
    text(44,159,"Horizontal tail from above",23,bold=True)
    text(44,189,"The colors track row k = 54 as RIM0 changes.",18,muted)
    # Block 17. The upper patch is shown at unit aspect in the x,y plane.
    rows = range(11,53)
    pts = [nodes["base"][66*i+k] for i in rows for k in range(66)]
    x0,y0 = [min(a) for a in list(zip(*pts))[:2]]
    factor = min(447/(max(p[0] for p in pts)-x0),450/(max(p[1] for p in pts)-y0))
    def xy(i,k,key="base"):
        x,y,_ = nodes[key][66*i+k]
        return 67+factor*(y-y0),226+factor*(x-x0)
    for i in rows:
        path([xy(i,k) for k in range(66)],"#b7cbd0",.9)
    for k in range(66):
        path([xy(i,k) for i in rows],"#9db6bf",.9)
    for i in (11,52):
        path([xy(i,k) for k in range(66)],ink,1.5)
    for k in (0,65):
        path([xy(i,k) for i in rows],ink,2)
    for key,_,color in SERIES:
        path([xy(i,53,key) for i in rows],color,3.4)
        for i in (11,52):
            dot(*xy(i,53,key),color,4)
    text(62,279,"Root",17,muted,anchor="end")
    text(317,320,"Leading edge",18,muted)
    path([(313,327),xy(52,49)],muted)
    text(126,601,"Trailing edge",18,muted)
    path([(225,581),xy(11,50)],muted)
    text(427,696,"Tip rim",17,muted)
    path([(486,689),xy(11,65)],muted)
    text(468,242,"Flow",16,muted,anchor="middle")
    path([(468,255),(468,300)],muted,1.8)
    path([(461,291),(468,300),(475,291)],muted,1.8)
    def chart(title,intervals,top,unit):
        text(610,top,title,23,bold=True)
        text(610,top+30,unit,18,muted)
        ticks = scale(intervals)
        def xpos(v):
            return 739 + 309*(v-ticks[0])/(ticks[-1]-ticks[0])
        for t in ticks:
            u = xpos(t)
            path([(u,top+51),(u,top+203)],muted if not t else line,1.2)
            text(u,top+227,f"{t:g}".replace("-","−"),16,muted,False,"middle")
        for j,(key,label,color) in enumerate(SERIES):
            y = top+76+51*j
            text(610,y+6,label,18,color,True)
            a,b,v = map(xpos,intervals[key])
            path([(a,y+5),(b,y+5)],color,3.5)
            for edge in (a,b):
                path([(edge,y-1),(edge,y+11)],color,2)
            path([(v,y+5),(v,y-7)],color,2)
            dot(v,y-7,color,6)
            label = f"{intervals[key][2]:+.3f}".replace("-","−") if key != "base" else "0.000"
            text(1169,y+6,label,19,ink,True,"end")
    chart("Change in aircraft drag",drag,159,"Drag counts relative to the final default value.")
    path([(610,408),(1175,408)],line)
    chart("Change in pitching moment",moment,445,"Moment coefficient relative to the final default value, × 10⁴.")
    text(610,711,"Bars span the final 1,000 iterations. Dots mark final values.",17,muted)
    return "\n".join(svg+["</g>","</svg>",""])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path,help="directory with base, low and high10 mesh folders")
    p.add_argument("tables",type=Path,help="directory with tail_mesh.csv and tail_flow.csv")
    p.add_argument("--out",required=True,type=Path,help="new SVG file")
    a = p.parse_args()
    try:
        figure = render(*inputs(a.root,a.tables))
        with a.out.open("x",encoding="utf-8") as out:
            out.write(figure)
    except (ArithmeticError,ValueError,OSError,TypeError,KeyError,IndexError,csv.Error) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
