#!/usr/bin/env python3
"""Post-process NASA Test 197 and existing ASTRA WBH runs. Never launches CFD.

From the ASTRA root, use python3 tools/crm_compare.py --out runs/crm-study
with --archive PATH if grids/ and runs/ live in a different directory.
Add --forces-only to work from docs/results/runs.csv alone.
The six public NASA files are fetched into memory or read from --inputs.
The outputs contain only aggregate pressure discrepancies and derived metrics.
"""
import argparse
import array
import struct
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
from statistics import mean, stdev
import sys
from urllib.request import urlopen
from zipfile import ZipFile

sys.dont_write_bytecode = True
NASA = 'https://commonresearchmodel.larc.nasa.gov/wp-content/uploads/sites/7/'
HASHES = {
    't197R92.csv': '6f80db5ae4a72100f0cc2dcb7b7f631d65d579ea6737a63e9ab1109af535bb48',
    't197R97.csv': 'cd93ad544c8b8323a890f52404b1120cf7f8566750ef45f13f91471303a636f0',
    't197R99.csv': '04f9306f6e5ddb20b2982eeeb8ad9113b05ec8edf7641bfcdb7e8c13e457df8b',
    't197R92p.dat_.zip': '9840eaebc1151e060279301c2d5b323ad09876cd6a03c850144924134fb124b5',
    't197R97p.dat_.zip': 'd6e1b389e5095c363374047f8859e02c1b29ad8efb4e06e306a013c1caf73cc4',
    't197R99p.dat_.zip': 'e67ff4ca0977bed0ec8aefb1890b603fe7fd6f72401f3964e6302423563fc6bf',
}
ETA = (.131, .201, .283, .397, .502, .603, .727, .846, .950)
TARGET = .500
# Vassberg et al., 2010, Table IV. CFD extrapolations only.
DPW = {'CDWALL': .02701, 'CMWALL': -.04025, 'AWALL': 2.340}


def source(file, folder):
    if folder:
        data = (folder / file).read_bytes()
    else:
        date = '2014/10/' if file.endswith('.csv') else '2012/11/'
        with urlopen(NASA + date + file, timeout=45) as response:
            data = response.read()
    if hashlib.sha256(data).hexdigest() != HASHES[file]:
        raise ValueError('Source changed, verify before reuse: ' + file)
    return data


def tap_sets(run, bracket, folder):
    raw = source(f't197R{run}p.dat_.zip', folder)
    with ZipFile(io.BytesIO(raw)) as z:
        text = z.read(f't197R{run}p.dat').decode('ascii')
    out = []
    for force in bracket:
        point = int(force['POINT'])
        taps = {}
        for block in text.split('DATASETAUXDATA Run')[1:]:
            lines = block.splitlines()
            if int(float(lines[1].split('"')[1])) != point:
                continue
            if abs(float(lines[5].split('"')[1]) - force['CLWALL']) > .000051:
                raise ValueError('Pressure and force records differ in lift')
            eta = float(re.search(r'Eta=([.0-9]+)', lines[6]).group(1))
            data = [tuple(map(float, row.split())) for row in lines[7:] if row.strip()]
            nose = next(i for i, (x, cp) in enumerate(data) if x == 0)
            for j, (x, cp) in enumerate(data):
                # Each NASA zone runs aft to nose along the upper surface, then aft below.
                if j > 0 and (data[j-1][0] < x) != (j > nose):
                    raise ValueError('Unexpected pressure tap ordering')
                if x <= 0 or x >= 1 or cp == -888:
                    continue
                if not -3 < cp < 1.5:
                    raise ValueError('Unrecognized pressure value')
                key = (eta, 'upper' if j < nose else 'lower', x)
                if key in taps:
                    raise ValueError('Duplicate pressure location')
                taps[key] = cp
        if sorted(set(k[0] for k in taps)) != list(ETA):
            raise ValueError('Missing pressure cuts')
        out.append(taps)
    return out


def experiment(run, folder, pressures):
    raw = source(f't197R{run}.csv', folder).decode('ascii')
    rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(raw.splitlines())]
    brackets = [(a,b) for a,b in zip(rows,rows[1:]) if a['CLWALL'] < TARGET < b['CLWALL']]
    if len(brackets) != 1:
        raise ValueError('Expected one ascending bracket')
    lo, hi = brackets[0]
    for r in (lo,hi):
        if (r['TEST'], r['RUN'], r['CONFIG'], r['CONFTS'], r['CONFT']) != (197, run, 3, 1, 0):
            raise ValueError('Unexpected configuration')
        if abs(r['MWALL']-.85) > .002 or abs(r['CREYN']-5) > .02:
            raise ValueError('Unexpected flow condition')
    # Follow the interpolation variables from DPW-IV summary section VI.
    def weight(power):
        a, b = lo['CLWALL']**power, hi['CLWALL']**power
        return (TARGET**power-a)/(b-a)
    def blend(x,y,w):
        return x+w*(y-x)
    coefficients = {k: blend(lo[k],hi[k],weight(2 if k == 'CDWALL' else 1))
                    for k in ('CDWALL','CMWALL','AWALL','MWALL','CREYN','THETA6')}
    coefficients['CD_linear_CL'] = blend(lo['CDWALL'],hi['CDWALL'],weight(1))
    cp = {}
    if pressures:
        a, b = tap_sets(run, (lo,hi), folder)
        if a.keys() != b.keys():
            raise ValueError('Pressure locations differ in bracket')
        cp = {key:blend(a[key],b[key],weight(1)) for key in a}
    return coefficients, cp


def rms(values):
    return math.sqrt(mean(v*v for v in values))


def wing_cuts(surface, grid, stations):
    # Block 1 uses chordwise i, normal j and spanwise k. The span coordinates
    # vary with i on the swept inner wing. Slice *each* chord station at y
    # before taking the leading and trailing x extrema of the nodal cut.
    with surface.open() as f:
        wing = [(float(r['x']),float(r['y']),float(r['z']),float(r['cp']))
                for r in csv.DictReader(f) if r['wall_name']=='wing']
    with (grid/'grid.x').open('rb') as f:
        blocks, = struct.unpack('<i',f.read(4))
        ni,nj,nk = struct.unpack('<%di'%(3*blocks),f.read(12*blocks))[:3]
        X,Y = array.array('d'),array.array('d')
        for col in (X,Y):
            col.fromfile(f,ni*nj*nk)
            if sys.byteorder!='little':
                col.byteswap()
    n = nk-1
    if len(wing)%n:
        raise ValueError('Unexpected wing size')
    lines = [wing[i:i+n] for i in range(0,len(wing),n)]
    first = (ni-1-len(lines))//2
    nodes = [[(X[i+ni*nj*k],Y[i+ni*nj*k]) for k in range(nk)]
             for i in range(first,first+len(lines)+1)]
    for line in lines+nodes:
        if any(a[1]>=b[1] for a,b in zip(line,line[1:])):
            raise ValueError('Expected increasing span stations')
    out = {}
    for y in stations:
        def cut(line):
            for a,b in zip(line,line[1:]):
                if a[1]<=y<=b[1]:
                    t=(y-a[1])/(b[1]-a[1])
                    return tuple(u+t*(v-u) for u,v in zip(a,b))
            raise ValueError('Span location outside mesh samples')
        edges=[cut(line)[0] for line in nodes]
        le,te=min(edges),max(edges)
        values=[((x-le)/(te-le),z,cp) for x,_,z,cp in map(cut,lines)]
        nose=min(range(len(values)),key=lambda j:values[j][0])
        a,b=values[:nose+1],values[nose:]
        if mean(p[1] for p in a)<mean(p[1] for p in b):
            a,b=b,a
        out[y]={side:sorted((p[0],p[2]) for p in branch) for side,branch in [('upper',a),('lower',b)]}
    return out


def pressure_rows(archive, name, taps):
    grid = archive/'grids'/Path(name).parent
    y = {eta: eta*2313.5/(2*275.8) for eta in ETA}
    sections = wing_cuts(archive/'runs'/name/'surface.csv',grid,list(y.values()))
    residuals = {}
    for key, repeats in taps.items():
        eta, side, x = key
        cut = sections[y[eta]][side]
        if not cut[0][0] <= x <= cut[-1][0]:
            raise ValueError('Tap outside chordwise CFD samples')
        (x0,p0),(x1,p1)=next((a,b) for a,b in zip(cut,cut[1:]) if a[0]<=x<=b[0] and b[0]>a[0])
        residuals[key] = p0+(p1-p0)*(x-x0)/(x1-x0)-mean(repeats)
    for station in ('all',)+ETA:
        for surface in ('both','upper','lower'):
            points = [k for k in residuals if (station=='all' or k[0]==station)
                      and (surface=='both' or k[1]==surface)]
            errors = [residuals[k] for k in points]
            worst = max(points,key=lambda k:abs(residuals[k]))
            yield dict(run=name,eta=station,surface=surface,n_taps=len(points),
                       rms_delta_cp=rms(errors),mean_delta_cp=mean(errors),
                       max_abs_delta_cp=abs(residuals[worst]),worst_eta=worst[0],
                       worst_side=worst[1],worst_x_c=worst[2],
                       rms_repeat_sd_cp=rms(stdev(taps[k]) for k in points))


def save(path, rows):
    with path.open('w',newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k:format(v,'.10g') if isinstance(v,float) else v for k,v in row.items()})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--astra', type=Path, default=Path.cwd())
    p.add_argument('--archive', type=Path)
    p.add_argument('--inputs', type=Path)
    p.add_argument('--forces-only', action='store_true')
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    root = args.astra.resolve()
    archive = (args.archive or root).resolve()
    setup = json.loads((root/'cases/crm_wbt.json').read_text())
    ref = setup['reference']
    checks = ((setup['mach'],.85), (setup['reynolds'],5e6), (setup['target_cl'],TARGET),
              (setup['reynolds_length'],1.),(ref['chord'],1.), (ref['area'],297360/275.8**2),
              (ref['moment_center'][0],1325.9/275.8),(ref['moment_center'][2],177.95/275.8))
    if not setup['half_model'] or not all(math.isclose(a,b) for a,b in checks):
        raise ValueError('Case or reference conventions differ')
    samples = [experiment(run,args.inputs,not args.forces_only) for run in (92,97,99)]
    avg = {k: mean(row[k] for row,_ in samples) for k in samples[0][0]}
    sd = {k: stdev(row[k] for row,_ in samples) for k in samples[0][0]}
    taps = {k: [cp[k] for _,cp in samples] for k in samples[0][1]}
    forces, pressures = [], []
    with (root/'docs/results/runs.csv').open() as f:
        for row in csv.DictReader(f):
            name = row['run']
            if not name.startswith(('crm_wbt/','crm_wbt_display/')):
                continue
            cl,cd,cm,alpha = (float(row[k]) for k in ['cl','cd','cm','alpha_deg'])
            if row['status']!='converged' or abs(cl-TARGET)>.001:
                raise ValueError('Outside fixed-lift case')
            r = dict(run=name,cells=row['cells'],cl=cl,cd=cd,cm=cm,alpha_deg=alpha)
            for label,base in [('dpw4_extrap',DPW),('ntf197',avg)]:
                r['delta_cd_counts_'+label] = 1e4*(cd-base['CDWALL'])
                r['delta_cm_'+label] = cm-base['CMWALL']
                r['delta_alpha_deg_'+label] = alpha-base['AWALL']
            forces.append(r)
            if not args.forces_only:
                full = json.loads((archive/'runs'/name/'forces.json').read_text())
                for key in ('cl','cd','cm'):
                    if abs(full['total'][key]-r[key])>1e-8:
                        raise ValueError('Run list disagrees with archived forces')
                pressures.extend(pressure_rows(archive,name,taps))
    if len(forces)!=9:
        raise ValueError('Expected the nine archived WBH calculations')
    args.out.mkdir(exist_ok=True,parents=True)
    save(args.out/'crm_force_deltas.csv',forces)
    save(args.out/'crm_ntf_summary.csv',[dict(statistic='mean',**avg),dict(statistic='sample_sd',**sd)])
    if pressures:
        save(args.out/'crm_pressure_deltas.csv',pressures)
    print(len(forces),'WBH runs,',len(taps),'pressure comparison sites per run')


if __name__=='__main__':
    main()
