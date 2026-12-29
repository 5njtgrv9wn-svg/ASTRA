#!/usr/bin/env python3
"""Compare two matched M6 pressure series and separate mesh and SSTm changes."""
import argparse
import math
from pathlib import Path
import sys
from xml.sax.saxutils import escape
if __package__:
    from .m6_a606 import CELLS, ETA, check, rms, rows, targets, write
else:
    from m6_a606 import CELLS, ETA, check, rms, rows, targets, write


def outer(tap):
    e,side,x=tap
    return e>=.8 and side=='upper' and .04<=x<=.30


def read_series(folder, a1, obs):
    meta={}
    data={}
    for row in rows(folder/'m6_a606_runs.csv'):
        grid=row['mesh']
        check(not row.get("previous_iterations"),"compare only the original runs in a matched series")
        check(grid in CELLS and grid not in meta and int(row['cells'])==CELLS[grid]
              and float(row['a1'])==a1 and row['status'] in ('converged','stalled'),
              'unexpected or duplicate run')
        meta[grid]=row
        data[grid]={}
    for row in rows(folder/'m6_a606_taps.csv'):
        group=data[row['mesh']]
        tap=float(row['eta']),row['side'],float(row['x_c'])
        value=float(row['cp_calculated'])
        check(tap not in group and tap in obs and math.isfinite(value)
              and abs(value-obs[tap]-float(row['error_cp']))<1e-8, 'mismatched measured or calculated pressure')
        group[tap]=value
    check(data and all(d.keys()==obs.keys() for d in data.values()),'incomplete tap list')
    for grid,d in data.items():
        check(abs(float(meta[grid]['rms_cp'])-rms([v-obs[k] for k,v in d.items()]))<1e-8,'wrong RMS')
    return meta,data


def change(a,b):
    check(a.keys()==b.keys(),'different taps')
    return {k:a[k]-b[k] for k in a}


def effects(series,levels,obs):
    result=[]
    def record(label,values):
        for group in ('outer_front','remaining','all'):
            delta=[x for k,x in values.items() if group=='all' or outer(k)==(group=='outer_front')]
            result.append(dict(quantity=label,group=group,taps=len(delta),
                               mean=math.fsum(delta)/len(delta),rms=rms(delta),max_abs=max(map(abs,delta))))
    steps={}
    for n,grid in enumerate(levels):
        for a1 in (.31,.355):
            record(f'error_{grid}_{a1}', change(series[a1][grid],obs))
            if n:
                prev=levels[n-1]
                record(f'mesh_{grid}_minus_{prev}_{a1}',change(series[a1][grid],series[a1][prev]))
        steps[grid]=change(series[.355][grid],series[.31][grid])
        record('a1_change_'+grid,steps[grid])
        if n:
            record('interaction_'+grid+'_minus_'+prev,change(steps[grid],steps[prev]))
    return result


def paired_figure(series,levels,obs,complete):
    ink,note,grid,teal,rust='#142f42','#415c70','#d5e2e6','#007578','#aa431b'
    doc=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1220 924" role="img">',
         '<title>Upper surface pressure in the outer wing of the ONERA M6 at 6.06 degrees</title>',
         '<desc>Measured pressure and two SSTm settings at the same taps. '
         'Shading marks the forward band used for the error comparison.</desc>',
         '<rect width="1220" height="924" fill="white"/>',
         '<g font-family="Arial, Helvetica, sans-serif" stroke-linejoin="round">']
    def text(x,y,s,sz=16,color=note,w=400,anchor='start'):
        doc.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{sz}" font-weight="{w}" '
                   f'text-anchor="{anchor}">{escape(str(s))}</text>')
    def line(points,c,w=1,dash=''):
        extra=f' stroke-dasharray="{dash}"' if dash else ''
        d='M'+' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
        doc.append(f'<path d="{d}" fill="none" stroke="{c}" stroke-width="{w}"{extra}/>')
    def dot(x,y):
        doc.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.3" fill="white" stroke="{ink}" stroke-width="2"/>')
    def key(x,s,c,dash=''):
        line([(x,114),(x+38,114)],c,3,dash)
        text(x+46,120,s,16,ink)
    text(43,48,'ONERA M6    /    Upper surface of the outer wing',30,ink,700)
    text(43,82,'Pressure sampled at tunnel tap positions    •    6.06° incidence    •    Negative Cp points up',17)
    if not complete:
        text(1177,46,'Includes unconverged runs',17,rust,600,'end')
    dot(51,114)
    text(66,120,'Run 565',16,ink)
    key(200,'a₁ = 0.31',teal)
    key(358,'a₁ = 0.355',rust)
    dashes={level:'' if level==levels[-1] else ('8 5' if i==0 else '2 5') for i,level in enumerate(levels)}
    for i,level in enumerate(levels):
        key(721+i*153,level,ink,dashes[level])
    line([(43,146),(1177,146)],grid)
    taps={e:sorted(k for k in obs if k[0]==e and k[1]=='upper' and k[2]<=.5) for e in ETA[-4:]}
    visible=[d[k] for d in [obs]+[series[a][l] for a in series for l in levels]
             for keys in taps.values() for k in keys]
    lo=math.floor(min(visible)*2-.08)/2
    hi=math.ceil(max(visible)*2+.08)/2
    check(0<hi-lo<20,'pressure excursion outside plotting range')
    for i,(e,keys) in enumerate(taps.items()):
        left,top=92+(i%2)*590,204+(i//2)*327
        w,h=486,234
        def point(x,p):
            return left+2*x*w,top+(p-lo)*h/(hi-lo)
        text(left,top-20,f'η = {e:.2f}',20,ink,700)
        text(left-47,top-20,'Cp',16,ink,600)
        text(left+w,top-20,'x / chord',15,note,400,'end')
        doc.append(f'<rect x="{left+.08*w}" y="{top}" width="{.52*w}" height="{h}" fill="#e7f3f2"/>')
        for j in range(6):
            x=j/10
            line([point(x,lo),point(x,hi)],grid)
            text(point(x,hi)[0],top+h+23,f'{x:g}',14,note,400,'middle')
        for p in range(round(lo*2),round(hi*2)+1):
            line([point(0,p/2),point(.5,p/2)],grid if p else '#92aab5')
            text(left-12,point(0,p/2)[1]+5,f'{p/2:g}'.replace('-','−'),14,note,400,'end')
        for level in levels:
            for cap,color in [(.31,teal),(.355,rust)]:
                line([point(k[2],series[cap][level][k]) for k in keys],color,
                     2.6 if level==levels[-1] else 2,dashes[level])
        for k in keys:
            dot(*point(k[2],obs[k]))
    line([(43,825),(1177,825)],grid)
    text(43,858,'Shading marks 0.04 ≤ x/c ≤ 0.30. The four highlighted sections contain 29 upper-surface taps in this band.',17,ink)
    text(43,888,'The band was selected after an exploratory calculation. Line segments join computed values at the measured positions.',16)
    return '\n'.join(doc+['</g></svg>', ''])


def compare(base,alt,out):
    raw=targets(Path(__file__).resolve().parents[1])
    obs={(e,s,x):v for (e,s),line in raw.items() for x,v in line}
    left,b=read_series(base,.31,obs)
    right,a=read_series(alt,.355,obs)
    check(left.keys()==right.keys() and len(left)>=2,'need matching grids at two or more resolutions')
    levels=[l for l in CELLS if l in left]
    for l in levels:
        for key in ('device','precision','grid_sha256','nmf_sha256','solver_sha256'):
            check(left[l][key]==right[l][key],f'{l} comparison differs in {key}')
    complete=all(t['status']=='converged' and t['forces_steady']=='True' for m in (left,right) for t in m.values())
    series={.31:b,.355:a}
    metrics=effects(series,levels,obs)
    for row in metrics:
        row['all_runs_converged']=complete
    svg=paired_figure(series,levels,obs,complete)
    out.mkdir(parents=True,exist_ok=False)
    write(out/'m6_changes.csv',metrics)
    (out/'m6_outer.svg').write_text(svg,encoding='utf8')
    return 0 if complete else 3


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('baseline',type=Path,help='results folder for a1 = 0.31')
    ap.add_argument('modified',type=Path,help='results folder for a1 = 0.355')
    ap.add_argument('out',type=Path,help='new paired report directory')
    a=ap.parse_args()
    try:
        sys.exit(compare(a.baseline,a.modified,a.out))
    except (OSError,KeyError,ValueError) as err:
        sys.exit(f'M6 paired comparison failed: {err}')
