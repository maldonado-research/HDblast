"""Bulk tangential pressure from the six accepted collect_wave histories."""
import csv
from pathlib import Path
import sys

import numpy as np

here = Path(__file__).resolve().parent


def history(cache, grid, drive):
    key = grid+'_'+drive
    with np.load(cache/(key+'.npz')) as src:
        d = src['d']
    assert d.shape[1] in (35,39) and np.isfinite(d).all()
    assert d[0,0]==2 and np.all(np.diff(d[:,0])>0) and d[-1,23]>.640
    d = d[:np.searchsorted(d[:,23],.640)]
    R,rho,rhoq,tau,X,eta,D,P,wall = d[:,[0,2,4,5,9,10,26,29,30]].T
    b = float(drive=='offset')
    # R times the explicit radius derivative of the direct drive energy.
    slope = R**2*(drive!='disabled')*np.maximum(X,0.)**3*(
        d[:,21]-3*R*b*d[:,20]+2*R**2*b*b)
    reservoir = 1.e-4*D/R**4
    r = rho-rhoq-reservoir
    w = wall-(rhoq+reservoir-1.e-4*slope/R**4)/3
    # Scalar surface density r and pressure w alone give the angular term.
    A = .75*((r-w)/.05-128*.0055**2*(1+X))
    if d.shape[1]==39:
        from_chars = (d[:,35]+d[:,36])/2-2*P
        assert max(abs(A-from_chars))<1.e-13
        A = from_chars
    E = P+A
    t = (r+w)/.1-E
    assert max(abs(t-((5*w-r)/.2+96*.0055**2*(1+X)-P)))<1.e-13
    # Find the signed minimum without a ratio or a cut on energy.
    i = int(np.argmin(t))
    check = (2.025<=R)&(R<=2.20)
    assert check[i] and X[i]<-.96 and E[i]>.002
    assert min(E[check])>.00024 and max(t[check])<-.00022
    crossing, = np.flatnonzero((t[:-1]<0)&(t[1:]>=0)&(R[:-1]>2.20))
    row = dict(run=key,node=i,R=R[i],tau=tau[i],eta=eta[i],t=t[i],E=E[i],
               tOverE=t[i]/E[i],trace=3*t[i]-A[i],excess=X[i],
               strongNodes=int(check.sum()),strongMaxT=max(t[check]),
               lastNegativeR=R[crossing],nextR=R[crossing+1])
    return row,R,t


def compute(cache):
    for drive in ('disabled','centered','offset'):
        pilot,R,t = history(cache,'pilot',drive)
        mesh,r,u = history(cache,'mesh',drive)
        # bulk.inputs uses exactly twice as many emitter steps on Mesh.
        n = np.searchsorted(R,2.22,side='right')
        assert max(abs(R[:n]-r[:2*n:2]))<4.e-10
        error = max(abs(t[:n]-u[:2*n:2]))
        assert error<3.e-11 and abs(pilot['t']-mesh['t'])<3.e-9
        print(drive,pilot['t'],mesh['t'],'paired pressure difference',error)
        yield pilot
        yield mesh


if __name__=='__main__':
    if not __debug__ or len(sys.argv) not in (2,3) or sys.argv[2:] not in ([],['--write']):
        raise SystemExit('python3 -IB early.py CACHE [--write]')
    rows = list(compute(Path(sys.argv[1])))
    if sys.argv[2:]:
        with (here/'early.csv').open('w',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with (here/'early.csv').open() as f:
        for old,new in zip(csv.DictReader(f),rows,strict=True):
            assert old.keys()==new.keys() and old['run']==new['run']
            assert all(abs(float(old[k])-x)<1.e-9 for k,x in new.items() if k!='run')
