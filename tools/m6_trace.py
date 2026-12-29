#!/usr/bin/env python3
"""Draw equal-length force windows and the pressure errors at saved M6 iterations."""
import argparse
import csv
import math
from pathlib import Path
from xml.sax.saxutils import escape

if __package__:
    from . import m6_a606 as m6
    from .memory import require
else:
    import m6_a606 as m6
    from memory import require


def render(intervals, states, table):
    require(len(intervals) > 0 and len(states) >= 2 and len(table) == 271,
            "need a complete force window and at least two pressure states")
    iters = [int(r["iteration"]) for r in states]
    last = iters[-1]
    level, status = states[-1]["mesh"],states[-1]["status"]
    a1 = float(states[-1]["a1"])
    require(level in m6.CELLS and status in ("stalled","converged") and 0 < a1 < 1
            and iters == sorted(set(iters)) and iters[0] > 0
            and len(intervals) == last//1000, "inconsistent M6 states or windows")
    curves = [(label,color,[]) for label,color in (("Lift","#007578"),("Drag","#aa431b"))]
    for i,r in enumerate(intervals):
        end = last-1000*(len(intervals)-i-1)
        require(end == int(r["last"]) == int(r["first"])+999, "mismatched window")
        for j,(key,limit) in enumerate((("cl",1e-3),("cd",5e-5))):
            w = float(r[key+"_range"])
            require(math.isfinite(w) and w >= 0 and
                    math.isclose(w, float(r[key+"_max"])-float(r[key+"_min"]), abs_tol=1.e-12),
                    "inconsistent force range")
            curves[j][2].append((end,w/limit))
    actual = {(e,s,x):v for (e,s),line in m6.targets(Path(__file__).resolve().parents[1]).items()
              for x,v in line}
    keys = [(float(r["eta"]),r["side"],float(r["x_c"])) for r in table]
    require(len(set(keys)) == len(actual) and set(keys) == actual.keys(), "unexpected taps")
    obs = [actual[k] for k in keys]
    require(all(abs(v-float(r["observed"])) < 1.e-9 for v,r in zip(obs,table)), "reference mismatch")
    saved = [[float(r["iter_"+str(i)]) for r in table] for i in iters]
    for j,r in enumerate(table):
        v = [z[j] for z in saved]
        require(abs(max(v)-min(v)-float(r["cp_range"])) < 1.e-9, "inconsistent pressure range")
    error,change = [],[]
    for i,row,p in zip(iters,states,saved):
        require(row["mesh"] == level and float(row["a1"]) == a1, "different flow cases")
        for line,ref,field in ((error,obs,"rms_cp"),(change,saved[-1],"rms_to_last")):
            d = m6.rms([a-b for a,b in zip(p,ref)])
            require(math.isfinite(d) and abs(d-float(row[field])) < 1.e-9,"inconsistent pressure RMS")
            line.append((i,d))
    ink,muted,rules = "#142f42","#415c70","#d5e2e6"
    gold,purple = "#9a5304","#604ca5"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 860" role="img">',
           '<title>ONERA M6 force stability and pressure variation at 6.06 degrees</title>',
           '<desc>Each force range covers 1,000 iterations. The pressure points represent saved flow states.</desc>',
           '<rect width="1160" height="860" fill="white"/>',
           '<g font-family="Arial,Helvetica,sans-serif" stroke-linecap="round" stroke-linejoin="round">']
    def text(x,y,s,size=16,color=muted,weight=400,anchor="start"):
        svg.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{color}" font-size="{size}" '
                   f'font-weight="{weight}" text-anchor="{anchor}">{escape(s)}</text>')
    def line(points,color=rules,width=1,dash=""):
        d = "M"+" ".join(f"{x:.2f},{y:.2f}" for x,y in points)
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" stroke="{color}" stroke-width="{width}" fill="none"{extra}/>')
    def key(x,y,label,color,dash=""):
        line([(x,y-5),(x+34,y-5)],color,3,dash)
        text(x+44,y,label,16,ink)
    def dots(points,color,alternate):
        line(points,color,2.6,"7 5" if alternate else "")
        for x,y in points:
            if alternate:
                svg.append(f'<rect x="{x-3.8:.2f}" y="{y-3.8:.2f}" width="7.6" height="7.6" fill="{color}"/>')
            else:
                svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.1" stroke="{color}" stroke-width="2" fill="white"/>')
    x0,x1 = 112,1089
    def x(i):
        return x0+(x1-x0)*i/last
    text(48,49,"ONERA M6    /    Steady iteration history",30,ink,700)
    text(48,84,f"6.06° incidence    •    SSTm at a₁ = {a1:g}    •    {m6.CELLS[level]:,} cells    •    {last:,} iterations",18)
    text(1091,49,status.capitalize(),22,"#aa431b" if status=="stalled" else "#007578",700,"end")
    line([(48,109),(1112,109)])
    text(48,151,"Force range divided by its stopping limit",21,ink,700)
    key(797,151,"Lift",curves[0][1])
    key(933,151,"Drag",curves[1][1],"7 5")
    # log10(1 + r) keeps a true zero representable. Tick labels give actual ratios.
    highest = max(1,max(r for _,_,v in curves for i,r in v))
    upper = max(1,math.ceil(math.log10(highest)))
    scale = math.log10(1+10**upper)
    y = lambda r: 399-212*math.log10(1+r)/scale
    svg.append(f'<rect x="{x0}" y="{y(1):.2f}" width="{x1-x0}" height="{399-y(1):.2f}" fill="#e6f4ee"/>')
    ticks = [0]+[10**j for j in range(upper+1)]
    for v in ticks:
        line([(x0,y(v)),(x1,y(v))], "#618d80" if v==1 else rules, 1.5 if v==1 else 1)
        text(x0-13,y(v)+5,f"{v:,}",15,muted,500,"end")
    for j,(_,color,seq) in enumerate(curves):
        dots([(x(i),y(v)) for i,v in seq],color,j)
    text(48,447,"Each point ends a separate 1,000-iteration window. The shaded band is below both limits on this scale.",16)
    text(48,474,"Lift limit 0.001    •    Drag limit 0.00005    •    Axis spacing follows log₁₀(1 + ratio). Residuals are checked separately.",16)
    text(48,527,"RMS difference in Cp at 271 taps",21,ink,700)
    key(668,527,"Against tunnel",gold)
    key(866,527,"Against last field",purple,"7 5")
    top = max(v for i,v in error+change)
    step = max(.01,math.ceil(top*1.02/.04)*.01)
    h = lambda v: 723-166*v/(4*step)
    for i in range(5):
        v = step*i
        line([(x0,h(v)),(x1,h(v))])
        text(x0-13,h(v)+5,f"{v:.2f}",15,muted,500,"end")
    for j,(data,c) in enumerate(((error,gold),(change,purple))):
        dots([(x(i),h(v)) for i,v in data],c,j)
    if x(iters[0])-x0 > 342:
        # Before the first stored field there is no pressure series to plot.
        peak = max(range(len(table)),key=lambda j:float(table[j]["cp_range"]))
        span,side,chord = keys[peak]
        svg.append(f'<rect x="{x0+20}" y="578" width="302" height="117" fill="#f2f7f9"/>')
        text(x0+38,605,"Largest local Cp range",17,ink,600)
        text(x0+38,646,f'{float(table[peak]["cp_range"]):.4f}',31,ink,700)
        text(x0+38,675,f"η = {span:.2f}    •    {side}    •    x/c = {chord:.5f}",15)
    axis = math.ceil(last/7000)*1000
    for i in list(range(0,last-axis//2,axis))+[last]:
        for bottom in (399,723):
            line([(x(i),bottom),(x(i),bottom+6)],muted)
            text(x(i),bottom+24,f"{i:,}",15,muted,400,"middle")
    text(600,780,"Solver iteration",17,ink,600,"middle")
    text(48,823,"Pressure is sampled only at saved fields. The iteration axis represents numerical progress through a steady solve.",16)
    return "\n".join(svg+["</g></svg>",""])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path,help="three CSV tables from m6_iterations.py")
    p.add_argument("output",type=Path,help="new SVG file")
    a = p.parse_args()
    try:
        require(a.output.suffix == ".svg","choose an SVG file")
        result = render(*(list(m6.rows(a.folder/f"m6_{name}.csv")) for name in ("windows","states","state_taps")))
        a.output.parent.mkdir(parents=True,exist_ok=True)
        with a.output.open("x",encoding="utf-8") as f:
            f.write(result)
    except (OSError,ValueError,KeyError,IndexError,TypeError,ArithmeticError,csv.Error) as e:
        p.error(str(e))


if __name__ == "__main__":
    main()
