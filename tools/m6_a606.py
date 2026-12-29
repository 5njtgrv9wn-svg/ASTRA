#!/usr/bin/env python3
"""Independent ONERA M6 run 565 / TMR case 2565 pressure comparison.

Python 3.9+, standard library. Run from ASTRA, or pass --root. Default is a
read-only plan. Only --run launches the solver. See docs/m6_a606.md for definitions.
"""
import argparse
import bisect
import csv
import json
import math
from pathlib import Path
import shlex
import struct
import subprocess
import sys
from xml.sax.saxutils import escape
if __package__:
    from .m6_shear import shear_metrics
    from .steady import check, digest, residual_audit
else:
    from m6_shear import shear_metrics
    from steady import check, digest, residual_audit

NAME = "onera_m6_a606"
SOURCE = "data/onera_m6/cp_experiment_a606.csv"
ETA = (.20, .44, .65, .80, .90, .96, .99)
SIDES = ("upper", "lower")
AREA, MAC, SPAN = 1.15315084119231, .801672958512342, 1.47601797621980
CELLS = {"coarse": 1497600, "medium": 2573824, "fine": 4966272}
RATES = {"coarse": (.231, .316), "medium": (.489, .520), "fine": (.812, .867)}


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(s for s in f if not s.startswith("#"))


def write(path, records):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        w.writeheader()
        for r in records:
            w.writerow({k: format(v, ".10g") if isinstance(v, float) else v for k,v in r.items()})


def case(root):
    c = read(root/"cases/onera_m6.json")
    check((c["mach"], c["reynolds"], c["reynolds_length"], c["temperature_K"], c["alpha_deg"],
           c["half_model"], c["target_cl"], c["turbulence"]["model"]) ==
          (.84, 14600000, 1, 300, 3.06, True, None, "SSTm"), "unexpected 3.06 degree base case")
    c.update(name=NAME, alpha_deg=6.06, data_files=[SOURCE], flux="roe", limiter="van_albada",
             reference=dict(area=AREA, chord=MAC, moment_center=[0.,0.,0.]), sections_eta=list(ETA))
    return c


def targets(root):
    obs = {(e,s): [] for e in ETA for s in SIDES}
    for row in rows(root/SOURCE):
        e, s = float(row["eta"]), row["surface"]
        x,z,p = (float(row[k]) for k in ("x_c","z_c","cp"))
        check(0 <= x <= 1 and math.isfinite(p) and (z > 0) == (s == "upper"), "invalid pressure tap")
        obs[e,s].append((x,p))
    for line in obs.values():
        line.sort()
        check(len(line) > 1 and all(x < u for (x,_),(u,_) in zip(line,line[1:])), "missing or repeated tap")
    check(sum(map(len, obs.values())) == 271, "expected 271 taps in case 2565")
    return obs


def invoke(root, *args):
    cmd = [str(a) for a in args]
    print(shlex.join(cmd), flush=True)
    subprocess.run(cmd, cwd=root, check=True)


def input_hashes(root, work, grid):
    files = {p:grid/p for p in ('grid.nmf','grid.x','grid.json')}
    files['case'] = work/(NAME+'.json')
    files['pressure_data'] = root/SOURCE
    files['bsp'] = root/'model/shapes/onera_m6.bsp'
    return {k:digest(p) for k,p in files.items()}


def output_hashes(folder):
    return {p:digest(folder/p) for p in ('status.json','history.csv','surface.csv','forces.json',
                                          'fields.json','fields.bin','sensor.bin')}


def restart_record(opts,level,grid,info):
    """Accept only an intact, stalled first leg with the same build, settings and grid."""
    base = opts.continue_from
    run = base/"runs"/level
    prior = read(base/"logs"/(level+".json"))
    check(base!=opts.work and "restart" not in prior and prior["returncode"]==3,
          "use a separate work folder and a stalled first leg")
    check(input_hashes(opts.root,base,grid)==prior["inputs"]==info["inputs"] and
          output_hashes(run)==prior["outputs"] and prior["build"]==info["build"],
          "restart inputs, build or saved outputs differ")
    s = read(run/"status.json")
    check(s["status"]=="stalled" and s["case"]==NAME and s["cells"]==CELLS[level]
          and s["alpha_deg"]==6.06 and s["turbulence"]=="SSTm" and s["sst_a1"]==opts.sst_a1
          and s["flux"]=="roe" and s["limiter"]=="van_albada" and not s["qcr"]
          and s["device"]==opts.device and s["precision"]==("single" if opts.device=="gpu" else "double")
          and math.isfinite(s["cfl"]) and s["cfl"]>0, "incompatible first leg")
    h = list(rows(run/"history.csv"))
    check(len(h)==s["iterations"] and all(int(t["iter"])==i for i,t in enumerate(h,1)),
          "incomplete first leg")
    residual_audit(level,s,h)
    return dict(outputs=prior["outputs"],iterations=s["iterations"],cfl=s["cfl"],
                peaks=s["residual_reference"],forces={k:float(h[-1][k]) for k in ("cl","cd","cm")})


def launch(opts, level, grid, folder):
    root,work = opts.root,opts.work
    cmd = ['solver/bin/cfd','--case',str(work/(NAME+'.json')),'--grid',str(grid),'--out',str(folder),
           '--device',opts.device,'--precision','single' if opts.device=='gpu' else 'double',
           '--max-iter',str(opts.max_iter),'--sst-a1',str(opts.sst_a1)]
    logs = work/'logs'
    logs.mkdir(exist_ok=True)
    receipt = logs/(level+'.json')
    info = dict(inputs=input_hashes(root,work,grid), command=cmd,
                build={name:digest(root/name) for name in ('solver/bin/cfd','solver/metal/kernels.metal',
                                                           'solver/metal/shared.h')})
    if opts.continue_from:
        info["restart"] = restart_record(opts,level,grid,info)
        cmd.extend(["--restart",str(opts.continue_from/"runs"/level),
                    "--cfl",str(info["restart"]["cfl"])])
    with receipt.open('x') as file:
        json.dump(info,file,indent=2)
    with (logs/(level+'.log')).open('x') as log:
        print(shlex.join(cmd),file=log,flush=True)
        print(shlex.join(cmd),flush=True)
        with subprocess.Popen(cmd,cwd=root,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT) as call:
            for line in call.stdout:
                print(line,end='',file=log,flush=True)
                print(line,end='',flush=True)
        if call.returncode not in (0,3):
            raise subprocess.CalledProcessError(call.returncode,cmd)
    check(info['inputs']==input_hashes(root,work,grid),'inputs changed during solution')
    check(info['build']['solver/bin/cfd']==digest(root/'solver/bin/cfd'),'solver replaced during solution')
    if opts.continue_from:
        check(info["restart"]==restart_record(opts,level,grid,info),"restart source changed during solution")
    info.update(outputs=output_hashes(folder),returncode=call.returncode)
    tmp = receipt.with_suffix('.tmp')
    tmp.write_text(json.dumps(info,indent=2)+'\n')
    tmp.replace(receipt)


def locate(opts, level):
    if opts.grid_root:
        return opts.grid_root/"onera_m6"/level
    local = opts.work/"grids/onera_m6"/level
    stock = opts.root/"grids/onera_m6"/level
    return stock if stock.exists() and not local.exists() else local


def solve(opts, level):
    root,work = opts.root,opts.work
    grid = locate(opts,level)
    result = work/"runs"/level
    check(not result.exists(), f"run exists at {result}, select --report or choose a new --work")
    if opts.grid_root:
        check(grid.exists(),f"no requested grid at {grid}")
    if not grid.exists():
        grid.parents[1].mkdir(parents=True, exist_ok=True)
        invoke(root,"mesh/bin/gen3d","onera_m6",level,grid.parents[1],root/"model/shapes/onera_m6.bsp")
        invoke(root,"mesh/bin/check",grid)
    info = read(grid/"grid.json")
    check(info["case"]=="onera_m6" and info["level"]==level and info["pass"] and
          info["cells_total"]==CELLS[level],"wrong mesh or mesh check failed")
    invoke(root,"solver/bin/cfd","--check-grid",grid)
    result.parent.mkdir(exist_ok=True)
    launch(opts,level,grid,result)


def linear(line, x):
    """Interpolate a sorted curve. Return nearest endpoint and flag outside its support."""
    j = bisect.bisect_left(line,(x,))
    if j == 0:
        return line[0][1], x < line[0][0]
    if j == len(line):
        return line[-1][1], True
    if line[j][0] == x:
        return line[j][1], False
    a,u = line[j-1]
    b,v = line[j]
    return u+(x-a)*(v-u)/(b-a),False


def edges(path, along, cross):
    """Read the wing nodes on j-min in block one. Skip all volume data."""
    with path.open("rb") as f:
        nb, = struct.unpack("<i",f.read(4))
        check(nb == 4,"expected four-block baseline grid")
        ni,nj,nk = struct.unpack("<3i",f.read(12))
        start = 4+12*nb
        wake = (ni-1-cross)//2
        check(wake > 0 and ni-1 == cross+2*wake and along < nk,"unexpected C-grid dimensions")
        points = []
        for k in range(along+1):
            offset = start+8*(ni*nj*k+wake)
            f.seek(offset)
            x = struct.unpack(f"<{cross+1}d",f.read(8*(cross+1)))
            f.seek(offset+8*ni*nj*nk)
            y, = struct.unpack("<d",f.read(8))
            points.append((y,min(x),max(x)))
    check(abs(points[0][2]-points[0][1]-1)<1e-6 and abs(points[-1][0]-SPAN)<1e-6,
          "expected normalized sharp M6 root and last station")
    return [(y,a) for y,a,b in points],[(y,b) for y,a,b in points]


def sections(grid,run):
    # Block one has one C-shaped wing patch. The three round cap patches
    # have a separate wall name and are beyond the last measurement plane.
    wall = [tuple(float(row[k]) for k in ("y","x","z","cp","cf","yplus"))
            for row in rows(run/"surface.csv") if row["wall_name"] == "wing"]
    return project(grid,wall), max(r[5] for r in wall),sum(r[4]<0 for r in wall)/len(wall)


def project(grid,wall):
    """Interpolate wall rows beginning with y, x, z, Cp to the seven tap stations."""
    check(wall and all(math.isfinite(v) for point in wall for v in point),"missing or nonfinite wing fields")
    n = next((i for i in range(1,len(wall)) if wall[i][0] <= wall[i-1][0]),0)
    check(n > 1 and len(wall)%(2*n) == 0,"unexpected spanwise patch order")
    lines = [wall[i:i+n] for i in range(0,len(wall),n)]
    leading,trailing = edges(grid/"grid.x",n,len(lines))
    out = {(e,s): [] for e in ETA for s in SIDES}
    for e in ETA:
        y = SPAN*e
        front,back = linear(leading,y)[0],linear(trailing,y)[0]
        for line in lines:
            j = bisect.bisect_left(line,(y,))
            check(0 < j < len(line),f"span {e} not bracketed by wing faces")
            a,b = line[j-1],line[j]
            u = (y-a[0])/(b[0]-a[0])
            x,z,p = (a[i]+u*(b[i]-a[i]) for i in (1,2,3))
            out[e,"upper" if z > 0 else "lower"].append(((x-front)/(back-front),p))
    for curve in out.values():
        curve.sort()
        check(len(curve)*2 == len(lines) and all(x < u for (x,_),(u,_) in zip(curve,curve[1:])),
              "invalid chordwise ordering")
    return out


def rms(a):
    return math.sqrt(math.fsum(v*v for v in a)/len(a))


def recovery(curve):
    """Find the largest pressure rise per chord after sampled peak suction.

    Restricting the search to the middle of the chord can entirely miss
    the early recovery of a separated outer section. Keep that original
    diagnostic separately for comparison.
    """
    xs,cp=min(curve,key=lambda point:point[1])
    slopes=[((q-p)/(u-x),x,u,q-p) for (x,p),(u,q) in zip(curve,curve[1:])]
    post=[r for r in slopes if r[1]>=xs and r[0]>0]
    mid=[r for r in slopes if .15<=(r[1]+r[2])/2<=.80 and r[0]>0]
    check(post and mid,'no positive recovery in sampled curve')
    steep=max(post)
    # Do not count two adjacent intervals on the same ramp as two peaks.
    alternate=max((r for r in post if r[2]<steep[1] or r[1]>steep[2]),default=None)
    slope,left,right,rise=steep
    return dict(suction_x=xs,suction_cp=cp,left=left,right=right,rise=rise,slope=slope,
                second_left=alternate[1] if alternate else None,
                second_right=alternate[2] if alternate else None,
                second_slope_ratio=alternate[0]/slope if alternate else None,
                restricted_left=max(mid)[1],restricted_right=max(mid)[2])


def band_integral(line, lo=.04, hi=.30):
    """Average a piecewise-linear mismatch over chord, including clipped end segments."""
    a,left=linear(line,lo)
    b,right=linear(line,hi)
    check(hi>lo and not left and not right,'band outside sampled chord')
    clipped=[(lo,a)]+[(x,v) for x,v in line if lo<x<hi]+[(hi,b)]
    return math.fsum(.5*(q+p)*(u-x) for (x,p),(u,q) in zip(clipped,clipped[1:]))/(hi-lo)


def compare(level,obs,curves):
    section, taps = [],[]
    for e in ETA:
        diff, mid, extended, fore = {}, [], [], []
        clipped = 0
        for side in SIDES:
            samples = []
            diff[side] = []
            for x,p in obs[e,side]:
                q,edge = linear(curves[e,side],x)
                # Sensitivity to the 0.55% chord extension in TMR section 3.2.
                alt = linear(curves[e,side],x/1.0055)[0]-p
                extended.append(alt)
                samples.append((x,q))
                clipped += int(edge)
                diff[side].append(q-p)
                if side == "upper" and .4 <= x <= .7:
                    mid.append(q-p)
                if side == "upper" and .04 <= x <= .30:
                    fore.append(q-p)
                taps.append(dict(mesh=level,eta=e,side=side,x_c=x,cp_calculated=q,error_cp=q-p,
                                 chord_sensitivity_error=alt,endpoint=int(edge)))
            if side == "upper":
                measured,calculated = recovery(obs[e,side]),recovery(samples)
                band=band_integral([(x,err) for (x,_),err in zip(samples,diff[side])])
        delta = diff["upper"]+diff["lower"]
        section.append(dict(mesh=level,eta=e,taps=len(delta),endpoints=clipped,rms_cp=rms(delta),
                            upper_rms=rms(diff["upper"]),lower_rms=rms(diff["lower"]),
                            mid_upper_bias=sum(mid)/len(mid),mid_upper_rms=rms(mid),chord_sensitivity_rms=rms(extended),
                            fore_upper_bias=math.fsum(fore)/len(fore),fore_upper_rms=rms(fore),
                            fore_upper_chord_bias=band,
                            **{"exp_"+k:v for k,v in measured.items()},
                            **{"calc_"+k:v for k,v in calculated.items()},
                            recovery_midpoint_shift=.5*sum(calculated[k]-measured[k] for k in ("left","right"))))
    return section,taps


def assess(opts,level,obs):
    grid,run = locate(opts,level),opts.work/"runs"/level
    info=read(opts.work/'logs'/(level+'.json'))
    check(info['inputs']==input_hashes(opts.root,opts.work,grid) and info['outputs']==output_hashes(run),
          f'{level}: saved inputs or solver outputs changed')
    check(("restart" in info)==bool(opts.continue_from),"supply --continue-from only for a restarted leg")
    previous = info.get("restart")
    if previous:
        check(previous==restart_record(opts,level,grid,info),"restart source changed since solution")
    s = read(run/"status.json")
    check(s["status"] in ("converged","stalled"), f"{level}: cannot compare run status {s['status']}")
    check(info['returncode']==(0 if s['status']=='converged' else 3),'status differs from return code')
    meta = read(grid/"grid.json")
    check(meta["case"]=="onera_m6" and meta["pass"] and meta["level"]==level and
          s["cells"]==meta["cells_total"]==CELLS[level], "wrong grid or failed mesh check")
    check(s["case"]==NAME and s["alpha_deg"]==6.06 and s["turbulence"]=="SSTm" and
          not s["qcr"] and s["flux"]=="roe" and s["limiter"]=="van_albada", "wrong case or numerics")
    check(s["sst_a1"]==opts.sst_a1 and s["device"]==opts.device and
          s["precision"]==("single" if opts.device=="gpu" else "double"),
          "wrong turbulence coefficient, device or precision")
    check(s["equations"]=="compressible" and not s["farfield_vortex"] and s["blocks"]==4,
          "wrong flow equations, boundary or block count")
    h = list(rows(run/"history.csv"))
    check(h and len(h)==s["iterations"] and all(int(r["iter"])==j and float(r["alpha"])==6.06
              and all(math.isfinite(float(x)) for x in r.values()) for j,r in enumerate(h,1)),
          "incomplete or nonfinite history, or incidence changed")
    def spread(name):
        values = [float(r[name]) for r in h[-1000:]]
        return max(values)-min(values)
    cl,cd = spread("cl"),spread("cd")
    force = read(run/"forces.json")
    check(force["status"]==s["status"] and force["alpha_deg"]==6.06 and
          all(math.isclose(float(h[-1][k]),force["total"][k],abs_tol=1.e-7,rel_tol=1.e-7)
              for k in ("cl","cd","cm")), "forces, status and history differ")
    curves,yplus,negative = sections(grid,run)
    shear = shear_metrics(grid,run)
    if previous:
        check(all(abs(float(h[0][k])-v)<=1e-6 for k,v in previous["forces"].items()),
              "initial forces do not match restart state")
    residuals = residual_audit(level,s,h,previous["peaks"] if previous else None)
    sections_cp,taps = compare(level,obs,curves)
    full = [r["error_cp"] for r in taps]
    outer = [r["error_cp"] for r in taps if r["eta"]>=.8 and r["side"]=="upper" and .04<=r["x_c"]<=.30]
    indices = [r["error_cp"] for r in taps if not r["endpoint"]]
    ratios = {f"rel_{k}":s["residual"][k]/v for k,v in s["residual_reference"].items()}
    drops = max(ratios.values()) <= 1e-4
    state = "4 orders" if drops else "roundoff floor" if s["status"]=="converged" else "insufficient drop"
    summary = dict(mesh=level,cells=s["cells"],device=s["device"],precision=s["precision"],a1=s["sst_a1"],
                   commit=s["commit"],cfl=s["cfl"],backoffs=s["cfl_backoffs"],
                   status=s["status"],iterations=len(h),seconds=s["time_seconds"],residual_check=state,
                   force_window=min(1000,len(h)),cl_range=cl,cd_range=cd,
                   forces_steady=len(h)>=1000 and cl<1e-3 and cd<5e-5,
                   cl=force["total"]["cl"],cd=force["total"]["cd"],cm=force["total"]["cm"],
                   max_yplus_wing=yplus,negative_cf_face_fraction=negative,**shear,
                   grid_sha256=info['inputs']['grid.x'],nmf_sha256=info['inputs']['grid.nmf'],
                   solver_sha256=info['build']['solver/bin/cfd'],
                   taps=len(taps),endpoints=len(taps)-len(indices),rms_cp=rms(full),
                   rms_without_endpoints=rms(indices),equal_section_rms=rms([r["rms_cp"] for r in sections_cp]),
                   outer_front_taps=len(outer),outer_front_bias=math.fsum(outer)/len(outer),
                   outer_front_rms=rms(outer),outer_front_share=sum(x*x for x in outer)/sum(x*x for x in full),
                   chord_sensitivity_rms=rms([r["chord_sensitivity_error"] for r in taps]),
                   upper_rms=rms([r["error_cp"] for r in taps if r["side"]=="upper"]),
                   lower_rms=rms([r["error_cp"] for r in taps if r["side"]=="lower"]),**ratios)
    if previous:
        summary.update(previous_iterations=previous["iterations"],
                       restart_field_sha256=previous["outputs"]["fields.bin"],
                       restart_cfl_limit=previous["cfl"],
                       max_initial_force_gap=max(abs(float(h[0][k])-v) for k,v in previous["forces"].items()))
    print(f"{level}   {s['status']}   Cp RMS {summary['rms_cp']:.5f}   {summary['endpoints']} endpoints"
          f"   CL range {cl:.3g}   CD range {cd:.3g}   {state}")
    return summary,sections_cp,taps,curves,residuals


def figure(obs,results):
    """Seven sections in span order and a summary. Negative pressure coefficients point up."""
    ink,note,grid = "#163348","#476273","#dce6eb"
    styles = {"coarse":("#a64c1f","7 4"),"medium":("#5f529e","3 4"),"fine":("#006d74","")}
    if len(results)==1:
        styles[results[0][0]["mesh"]] = ("#006d74","")
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1220" height="1350" viewBox="0 0 1220 1350" role="img">',
           '<title>ONERA M6 at 6.06 degrees, upper and lower surface pressure</title>',
           '<desc>Computed pressure profiles compared with Schmitt and Charpin tunnel data at seven span stations.</desc>',
           '<rect width="1220" height="1350" fill="white"/>',
           '<g font-family="Arial, Helvetica, sans-serif" stroke-linejoin="round">']
    def label(x,y,text,size=16,color=note,bold=False,anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{color}" '
                   f'font-weight="{700 if bold else 400}">{escape(str(text))}</text>')
    def line(points,color=grid,width=1,dash=""):
        d = "M"+" ".join(f"{x:.2f},{y:.2f}" for x,y in points)
        extra = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{extra}/>')
    def dot(x,y,side):
        fill = ink if side=="upper" else "white"
        svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3.6" fill="{fill}" stroke="{ink}" stroke-width="1.5"/>')
    def key(x,y,mesh):
        pen,dash = styles[mesh]
        line([(x,y-5),(x+39,y-5)],pen,2.7,dash)
        label(x+49,y,mesh,17,ink,True)

    label(41,49,"ONERA M6    /    Surface pressure at 6.06°",31,ink,True)
    a1 = results[0][0]["a1"]
    label(42,83,f"TMR 2565     •     Mach 0.84     •     Re = 14.6 million on the sharp root chord     •     SSTm, a₁ = {a1:g}",17)
    for i,side in enumerate(SIDES):
        dot(48+216*i,117,side)
        label(62+216*i,123,f"Measured {side}",17,ink)
    for i,(s,_,_,_) in enumerate(results):
        key(656+178*i,123,s["mesh"])
    incomplete = any(s["status"]!="converged" for s,_,_,_ in results)
    if incomplete:
        label(1178,47,"Unconverged runs included",18,"#a43d22",True,"end")
    if "previous_iterations" in results[0][0]:
        label(1178,123,f'Continuation after {results[0][0]["previous_iterations"]:,} iterations',
              16,ink,True,"end")
    line([(42,145),(1178,145)],"#9fb4bf")
    vals = [p for curves in [obs]+[r[-1] for r in results] for points in curves.values() for _,p in points]
    lo = min(-2.,math.floor(2*min(vals))/2)
    hi = max(1.5,math.ceil(2*max(vals))/2)
    check(hi-lo<20,"pressure excursion outside useful plotting range")
    for j,e in enumerate(ETA):
        x0,y0 = 94+592*(j%2),201+274*(j//2)
        w,h = 481,196
        def pt(x,p):
            return x0+x*w,y0+(p-lo)*h/(hi-lo)
        label(x0,y0-19,f"η = {e:.2f}",20,ink,True)
        label(x0+w,y0-19,"x / local chord",15,note,False,"end")
        label(x0-51,y0-19,"Cp",17,ink,True)
        for a in range(6):
            x,y = pt(a/5,hi)
            line([(x,y0),(x,y)])
            label(x,y+22,f"{a/5:g}",14,note,False,"middle")
        for a in range(int(lo*2),int(hi*2)+1):
            x,y = pt(0,a/2)
            line([(x,y),(x+w,y)],grid if a else "#92aab5",1 if a else 1.4)
            label(x-10,y+5,f"{a/2:g}".replace("-","−"),14,note,False,"end")
        for s,_,_,curves in results:
            color,dash = styles[s["mesh"]]
            for side in SIDES:
                line([pt(x,p) for x,p in curves[e,side]],color,2.4,dash)
        for side in SIDES:
            for x,p in obs[e,side]:
                dot(*pt(x,p),side)
    label(665,1010,"Pressure error at 271 taps",21,ink,True)
    for x,title in [(665,"Mesh"),(836,"RMS"),(947,"Upper"),(1050,"Lower"),(1176,"Status")]:
        label(x,1053,title,15,note,True,"start" if x==665 else "end")
    line([(665,1065),(1178,1065)])
    for n,(s,_,_,_) in enumerate(results):
        y=1096+33*n
        key(665,y,s["mesh"])
        for x,k in [(836,"rms_cp"),(947,"upper_rms"),(1050,"lower_rms")]:
            label(x,y,f"{s[k]:.4f}",16,ink,False,"end")
        label(1176,y,s["status"],16,ink if s["status"]=="converged" else "#a43d22",True,"end")
    label(665,1198,"The two computed branches use the same mesh style.",16)
    label(665,1223,"Negative Cp points up. Each tap has equal weight.",16)
    line([(42,1269),(1178,1269)],"#9fb4bf")
    label(42,1301,"Tunnel run 565    /    Mach 0.8372    /    Re = 11.71 million on blunt mean aerodynamic chord    /    Schmitt & Charpin",17,ink)
    label(42,1330,"η uses the last section semispan. Sparse taps and broad pressure recovery limit the precision of shock locations.",16)
    return "\n".join(svg+["</g></svg>",""])


def report(options,obs):
    results = [assess(options,l,obs) for l in options.levels]
    check(len({s["a1"] for s,*_ in results})==1, "different stress caps on different levels")
    folder = options.work/"results"
    folder.mkdir(exist_ok=True)
    write(folder/"m6_a606_runs.csv",[r[0] for r in results])
    write(folder/"m6_a606_sections.csv",[row for r in results for row in r[1]])
    write(folder/"m6_a606_taps.csv",[row for r in results for row in r[2]])
    write(folder/"m6_a606_residuals.csv",[row for r in results for row in r[4]])
    (folder/"m6_a606.svg").write_text(figure(obs,[r[:4] for r in results]), encoding="utf-8")
    print(f"Saved {folder}")
    return 0 if all(s["status"]=="converged" and s["forces_steady"] for s,*_ in results) else 3


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,default=Path.cwd(),help="ASTRA directory (default current directory)")
    ap.add_argument("--work",type=Path,help="case, runs and report folder (default ASTRA/runs/m6-a606)")
    ap.add_argument("--continue-from",type=Path,metavar="PREVIOUS_WORK",
                    help="continue a stalled level in a new work folder, limiting CFL to its last value")
    ap.add_argument("--grid-root",type=Path,help="existing parent of onera_m6, e.g. grids")
    ap.add_argument("--levels",nargs="+",choices=tuple(CELLS),default=["coarse"])
    ap.add_argument("--device",choices=("cpu","gpu"),default="gpu",help="CPU double or Metal single")
    ap.add_argument("--max-iter",type=int,default=24000)
    ap.add_argument("--sst-a1",type=float,choices=(.31,.355),default=.31)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--setup",action="store_true",help="only write the new case")
    mode.add_argument("--run",action="store_true",help="use or generate baseline grids, solve and report")
    mode.add_argument("--report",action="store_true",help="analyse completed runs without invoking solver")
    args = ap.parse_args()
    args.root = args.root.resolve()
    args.work = (args.work or args.root/"runs/m6-a606").resolve()
    if args.grid_root:
        args.grid_root = args.grid_root.resolve()
    args.levels = [l for l in CELLS if l in args.levels]
    if args.continue_from:
        args.continue_from = args.continue_from.resolve()
        check(len(args.levels)==1 and args.work!=args.continue_from,
              "use one level and a separate --work folder for the continuation")
        if args.run:
            check(not any((args.work/name).exists() for name in ("runs","logs","results")),
                  "choose a new continuation work folder")
        if not args.grid_root:
            local = args.continue_from/"grids"
            if (local/"onera_m6"/args.levels[0]).is_dir():
                args.grid_root = local
    check(args.max_iter>0,"iteration cap must be positive")
    template = case(args.root)
    obs = targets(args.root)
    casefile = args.work/(NAME+".json")
    print(f"Case 2565, Mach {template['mach']}, 6.06 degrees, Re_root = {template['reynolds']:.0f}")
    if not args.report:
        for l in args.levels:
            lo,hi = RATES[l]
            print(f"{l}  {CELLS[l]:,} cells  {locate(args,l)}")
            if args.device == "gpu":
                print(f"  Historical GPU estimate to cap: {args.max_iter*lo/60:.1f}–{args.max_iter*hi/60:.1f} min")
    if not (args.setup or args.run or args.report):
        print("Plan only. Select --setup, --run or --report.")
        return 0
    if not casefile.exists() and not args.report:
        args.work.mkdir(parents=True,exist_ok=True)
        with casefile.open("x",encoding="utf-8") as f:
            json.dump(template,f,indent=2)
            f.write("\n")
    check(read(casefile)==template,f"case differs from the TMR template at {casefile}")
    if args.setup:
        print(f"Prepared {casefile}")
        return 0
    if args.run:
        for l in args.levels:
            solve(args,l)
    return report(args,obs)


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, KeyError, IndexError, ValueError, struct.error, subprocess.CalledProcessError) as err:
        sys.exit(f"M6 comparison failed: {err}")
