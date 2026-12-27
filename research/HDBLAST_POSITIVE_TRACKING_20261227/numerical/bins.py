"""Integrate the original and corrected angular errors on fixed angular bins.
Python 3.12 with NumPy. Rebuild tables with --write, compare with no arguments.
"""
from pathlib import Path
from runpy import run_path
from math import fsum
import csv
import sys
import numpy as np

here = Path(__file__).resolve().parent
old = here.parents[1]/"HDBLAST_RADIATION_STORAGE_20261226"
profile = run_path(str(old/"obstruction/obstruction.py"))
source, deficit = profile["source"], profile["deficit"]
settings = [('A',.00010),('A',.00016),('B',.00010),('B',.00016)]
enclosures = [(5.23,29.22),(18.26,89.42),(10.24,53.32),(33.35,154.04)]


def table(n):
    # CDF and its slope on the unit shape. Invert once with bisection.
    y = np.linspace(0,1.25,n+1)
    lo, hi = np.zeros_like(y), np.ones_like(y)
    for _ in range(55):
        mid = (lo+hi)/2
        test = mid+(np.cbrt(mid)+1-np.cbrt(1-mid))/8 <= y
        lo = np.where(test,mid,lo)
        hi = np.where(test,hi,mid)
    u = (lo+hi)/2
    slope = np.zeros_like(y)
    v = u[1:-1]
    slope[1:-1] = 1/(1+(v**(-2/3)+(1-v)**(-2/3))/24)
    u[0],u[-1] = 0.,1.
    return u, slope


def integrate(mode,rate,bins,N):
    u,du = table(N)
    # q extends beyond all populated directions. Start with zero error at 0.50.
    q = np.linspace(0,.0015,bins+1)
    assert rate%1000==0
    count = 3*rate//10+1
    branch = (.00010,.00020,.00016,.00032)
    scale = np.array([1/(rate*T) for T in branch])[:,None,None]
    decay = np.exp(-scale)
    direct = 1+np.expm1(-scale)/scale
    delayed = 1-decay-direct
    histories = np.zeros((4,2,bins+1))
    last = None
    power,errors,trace = [],[],[]
    for idx in range(count):
        s = .5+idx/rate
        state = source(mode,s)
        J,f,ell,j,p,r = state
        y = np.clip((q-ell)/f,0,1.25)
        z = y*(N/1.25)
        i = np.minimum(z.astype(int),N-1)
        h = z-i
        cdf = u[i]+h*(u[i+1]-u[i])
        vel = (r+p*y)*(du[i]+h*(du[i+1]-du[i]))
        terms = []
        for T in branch:
            C = 1+T*j
            mass,edge = deficit(state,T)
            raw = T*vel
            signed = C*cdf-raw
            if mass == 0:
                delta = np.zeros_like(raw)
            elif r>0:
                delta = np.where(cdf<=edge,-signed,(C-signed)*(mass/(C+mass)))
            else:
                delta = np.where(cdf>=1-edge,C-signed,-signed*(mass/(C+mass)))
            assert abs(delta[0])+abs(delta[-1]) < 1e-15
            terms.append((raw,delta))
        forcing = J*np.array(terms)
        if last is not None:
            histories = decay*histories + delayed*last + direct*forcing
        last = forcing
        if idx<rate//50:
            continue
        err = np.abs(np.diff(histories[::2]+histories[1::2],axis=-1)).sum(axis=-1)/4
        weight = .5 if idx in (rate//50,count-1) else 1.
        power.append(J*weight)
        errors.append(err*weight)
        if idx%(rate//1000)==0:
            trace.append([s,*(err.flatten()*(1e6/J))])
    assert len(trace)==281
    return np.sum(errors,axis=0)*1e6/fsum(power), np.array(trace)


def run(write):
    rows = []
    series = []
    for mode in 'AB':
        prev = None
        for level in [1,2,4]:
            rate,bins,n = 12000*level,512*level,32768*level
            data,trace = integrate(mode,rate,bins,n)
            print(mode,rate,bins,'ppm',data.tolist(),flush=True)
            for t,row in zip([.00010,.00016],data):
                low,high = enclosures[settings.index((mode,t))]
                assert row[0]>(486 if t==.00010 else 778)
                assert low < row[1] < high
                rows.append([mode,t,rate,bins,*row])
            if level==4:
                assert np.max(abs(prev/data-1))<.015
            prev = data
        series.extend([[mode,*v] for v in trace])
    for name,head,expected in (
        ('means.csv','mode tau rate bins original_ppm corrected_ppm',rows),
        ('history.csv','mode age original_10 corrected_10 original_16 corrected_16',series)):
        path=here/name
        if write:
            with path.open('w',newline='') as f:
                w=csv.writer(f,lineterminator='\n')
                w.writerow(head.split())
                w.writerows(expected)
        with path.open() as f:
            entries=csv.reader(f)
            assert next(entries)==head.split()
            for row,ref in zip(entries,expected,strict=True):
                assert row[0]==ref[0] and np.allclose(np.array(row[1:],float),ref[1:],atol=1e-6,rtol=1e-9)


if __name__ == '__main__':
    if not __debug__ or sys.argv[1:] not in ([],['--write']):
        raise SystemExit("Use python3 -IB bins.py [--write]")
    run('--write' in sys.argv)
