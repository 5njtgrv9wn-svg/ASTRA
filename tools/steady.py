"""Shared checks of steady RANS histories and local input fingerprints."""
import hashlib
import math


def check(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for part in iter(lambda: stream.read(1024*1024), b''):
            h.update(part)
    return h.hexdigest()


def residual_audit(level,s,h,inherited=None):
    """Check the peak from this leg and any previous leg, and the two 500-step averages."""
    kind = "fresh-start" if inherited is None else "continued"
    records=[]
    for key in ('rho','mom','energy','k','omega'):
        series=[float(r['res_'+key]) for r in h]
        peak=s['residual_reference'][key]
        last=s['residual'][key]
        floor=s['residual_roundoff_estimate'][key]
        previous=0 if inherited is None else inherited[key]
        check(series and math.isfinite(previous) and previous>=0 and all(math.isfinite(v) and v>=0 for v in series)
              and peak>0 and math.isclose(max(previous,max(series)),peak,rel_tol=6e-7)
              and math.isclose(series[-1],last,rel_tol=6e-7),
              f'{level}: {key} residuals disagree with {kind} history')
        a=b=None
        if len(h)>=1000:
            a=math.fsum(series[-1000:-500])/500
            b=math.fsum(series[-500:])/500
        levelled=a is not None and b<1.25*a and a<1.25*b
        ok=last<=1e-4*peak or (s['precision']=='single' and levelled and floor is not None and last<=10*floor)
        if s['status']=='converged':
            check(len(h)>=1000 and ok,f'{level}: inconsistent convergence for {key}')
        records.append(dict(mesh=level,variable=key,peak=peak,last=last,relative=last/peak,
                            mean_first=a,mean_second=b,mean_ratio=b/a if a else None,
                            floor=floor,last_over_floor=last/floor if floor else None,passed=ok))
    return records
