#!/usr/bin/env python3
"""Rebuild the CRM pressure-drag comparison from nine surface solutions or an audited table."""
import argparse
import csv
import json
import math
from pathlib import Path
from xml.sax.saxutils import escape
import sys

if __package__:
    from . import wall_loads
    from .memory import require
else:
    import wall_loads
    from memory import require

ROOT = Path(__file__).resolve().parents[1]
LEVELS = ('coarse','medium','fine','display')
PARTS = {'Fuselage':('fuselage',),'Wing':('wing','wing_tip'),'Tail':('tail','tail_tip'),'Total':('total',)}


def manifest():
    with (ROOT/'docs/results/runs.csv').open() as f:
        jobs = [r for r in csv.DictReader(f) if r['run'].startswith(('crm_wbt/','crm_wbt_display/'))]
    require(len(jobs)==9 and len({r['run'] for r in jobs})==9,'expected nine reference solutions')
    return jobs


def collect(archive, check_volume=False):
    case = json.loads((ROOT/'cases/crm_wbt.json').read_text())
    require(case['half_model'] and case['mach']==.85 and case['target_cl']==.5
            and math.isclose(case['reference']['area'],297360/275.8**2),'unexpected CRM case')
    jobs = manifest()
    rows = []
    for level in LEVELS:
        paths = [Path(r['run']) for r in jobs if Path(r['run']).parent.name==level]
        grid = archive/'grids'/paths[0].parent
        require(all(p.parent==paths[0].parent for p in paths),'different grid names')
        rows.extend(wall_loads.audit(grid,case,[archive/'runs'/p for p in paths],check_volume))
    return rows


def inputs(rows):
    """Match the audited rows with the reference run table before taking differences."""
    wall_names = {w for group in PARTS.values() for w in group}
    index = {(r['level'],r['run'],r['wall']):r for r in rows}
    require(len(index)==len(rows)==9*len(wall_names),'missing or repeated wall rows')
    volume = any('cp_max_scaled' in r or 'cp_max_abs' in r for r in rows)
    series = {}
    for job in manifest():
        path = Path(job['run'])
        grid = path.parent.name
        walls = {k:index[grid,path.name,k] for k in wall_names}
        total = walls['total']
        for r in walls.values():
            if volume:
                require(0 <= float(r['cp_max_scaled']) <= wall_loads.SAMPLE_TOL
                        and float(r['cp_max_scaled']) <= float(r['cp_max_abs']) < math.inf,
                        f'{path}: failed first-cell Cp check')
            require(r['case']=='crm_wbt' and r['status']=='converged'
                    and r['model']==job['turbulence'] and r['limiter']==job['limiter']
                    and r['device']==job['device'] and r['precision']==job['precision']
                    and (not job['flux'] or r['flux']==job['flux'])
                    and (not job['qcr'] or str(r['qcr'])==job['qcr'])
                    and float(r['a1'])==float(job['sst_a1'])
                    and abs(float(r['alpha_deg'])-float(job['alpha_deg']))<=1e-7,
                    f'{path}: inconsistent record')
            require(str(r['passed'])=='True'
                    and abs(float(r['cd_from_cp'])-float(r['cd_pressure']))<=wall_loads.PRESSURE_TOL
                    and abs(float(r['cd_pressure'])+float(r['cd_friction'])-float(r['cd']))<=wall_loads.SUM_TOL,
                    f'{path}: failed drag checks')
        for k in ('cl','cd','cm'):
            require(abs(float(total[k])-float(job[k]))<=1.e-8, f'{path}: {k} differs from archive')
        if job['turbulence']=='SSTm' and float(job['sst_a1'])==.355:
            require(grid not in series and abs(float(total['cl'])-.5)<=.001,'unexpected lift or duplicate run')
            series[grid] = walls
    require(series.keys()==set(LEVELS),'need all four SSTm grids')
    return series


def decompose(before,after):
    """Split the drag change into a force-vector term and a change of projection."""
    def vector(row):
        angle = math.radians(float(row['alpha_deg']))
        c,s = math.cos(angle),math.sin(angle)
        d,l = float(row['cd_from_cp']),float(row['cl_from_cp'])
        return (c*d-s*l,s*d+c*l),(c,s)
    x,e = vector(before)
    y,f = vector(after)
    force = sum(.5*(b-a)*(u+v) for a,b,u,v in zip(x,y,e,f))
    turn = sum(.5*(b+a)*(v-u) for a,b,u,v in zip(x,y,e,f))
    require(abs(force+turn-(float(after['cd_from_cp'])-float(before['cd_from_cp'])))<1e-12,
            'pressure projection identity failed')
    return force,turn


def changes(series):
    before,after = series['fine'],series['display']
    rows=[]
    for label,names in PARTS.items():
        def counts(key):
            return 1e4*sum(float(after[n][key])-float(before[n][key]) for n in names)
        force,turn = map(sum,zip(*(decompose(before[n],after[n]) for n in names)))
        rows.append(dict(component=label,pressure_counts=counts('cd_from_cp'),force_change_counts=1e4*force,
                         projection_counts=1e4*turn,friction_counts=counts('cd_friction'),net_counts=counts('cd')))
    for name in list(rows[0])[1:]:
        require(abs(sum(r[name] for r in rows[:-1])-rows[-1][name])<1e-4,'parts do not sum to total')
    return rows


def figure(series,delta):
    ink,muted,teal,blue,line = '#112f3f','#415e6f','#006d71','#405991','#d8e2e6'
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1140 730" role="img" aria-labelledby="title desc">',
         '<title id="title">Pressure and friction drag at matched lift on the NASA CRM</title>',
         '<desc id="desc">Drag counts by mesh. Below, display minus fine contributions by component. '
         'The largest pressure change is on the fuselage.</desc>',
         '<rect width="1140" height="730" fill="white"/>','<g font-family="Arial, Helvetica, sans-serif">']
    def label(x,y,s,n=18,color=ink,bold=False,align='start'):
        out.append(f'<text x="{x:.2f}" y="{y}" font-size="{n}" font-weight="{700 if bold else 400}" '
                   f'text-anchor="{align}" fill="{color}">{escape(str(s))}</text>')
    def rect(x,y,w,h,color):
        out.append(f'<rect x="{x:.3f}" y="{y}" width="{w:.3f}" height="{h}" fill="{color}"/>')
    def signed(q):
        return f'{q:+.2f}'.replace('-','−')
    label(42,47,'Where the drag changes on the CRM',32,ink,True)
    label(42,80,'Wing, body and tail     /     Mach 0.85     /     Target lift 0.500     /     SSTm, a₁ = 0.355',19,muted)
    label(42,126,'Drag by mesh',22,ink,True)
    for x,color,title in [(350,teal,'Pressure'),(525,blue,'Friction')]:
        rect(x,112,22,14,color)
        label(x+32,126,title,18,muted)
    label(1096,126,'Total counts',18,muted,False,'end')
    for i,lev in enumerate(LEVELS):
        row=series[lev]['total']
        p,v = (float(row[k])*1e4 for k in ('cd_from_cp','cd_friction'))
        y=148+46*i
        label(42,y+23,lev.capitalize(),19)
        rect(172,y,2.40*p,32,teal)
        rect(172+2.40*p,y,2.40*v,32,blue)
        label(172+1.20*p,y+23,f'{p:.2f}',19,'white',True,'middle')
        label(172+2.40*p+1.20*v,y+23,f'{v:.2f}',19,'white',True,'middle')
        label(1096,y+23,f"{float(row['cd'])*1e4:.2f}",20,ink,True,'end')
    rect(42,345,1054,1,line)
    label(42,389,'Display minus fine',23,ink,True)
    label(42,420,'Changes in drag counts. The wing and horizontal tail include their tips.',18,muted)
    for x,s in [(715,'Pressure'),(913,'Friction'),(1096,'Net')]:
        label(x,461,s,18,muted,False,'end')
    label(555,461,'0',16,muted,False,'middle')
    rect(554,471,2,176,line)
    scale=344/max(abs(row['net_counts']) for row in delta)
    for i,row in enumerate(delta):
        y=482+46*i
        total=i==3
        label(42,y+18,row['component'],19,ink,total)
        size=scale*row['net_counts']
        rect(555+min(0,size),y,abs(size),21,ink if total else '#69879b')
        for x,name,color in [(715,'pressure',teal),(913,'friction',blue),(1096,'net',ink)]:
            label(x,y+18,signed(row[name+'_counts']),19,color,total or x==1096,'end')
    rect(42,667,1054,1,line)
    label(42,704,'One count is 0.0001 in drag coefficient. Grid layout and incidence both change. Values are rounded independently.',17,muted)
    return '\n'.join(out+['</g></svg>',''])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    mode=p.add_mutually_exclusive_group(required=True)
    mode.add_argument('--archive',type=Path,help='root with grids/ and runs/ for all nine calculations')
    mode.add_argument('--table',type=Path,help='regenerate comparison from the archived wall table')
    p.add_argument('--check-volume',action='store_true',help='also verify first-cell pressure in each archive')
    p.add_argument('--out',type=Path,required=True,help='new directory')
    args=p.parse_args()
    if args.table and args.check_volume:
        p.error('--check-volume requires --archive')
    if args.out.exists() or args.out.is_symlink():
        p.error('choose a new output folder')
    try:
        if args.table:
            with args.table.open() as src:
                rows=list(csv.DictReader(src))
        else:
            rows=collect(args.archive,args.check_volume)
        series=inputs(rows)
        delta=changes(series)
        svg=figure(series,delta)
        args.out.mkdir(parents=True)
        if not args.table:
            wall_loads.save(args.out/'crm_wall_loads.csv',rows)
        wall_loads.save(args.out/'crm_drag_changes.csv',delta)
        (args.out/'crm_drag.svg').write_text(svg,encoding='utf-8')
        print(args.out,len(rows),'pressure drag checks')
    except (OSError,ValueError,KeyError,ArithmeticError,IndexError,TypeError,csv.Error) as err:
        p.error(str(err))


if __name__=='__main__':
    main()
