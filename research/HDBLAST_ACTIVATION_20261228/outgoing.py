"""Extract the free spectra and final release windows using the coupled mean evolution."""
from pathlib import Path
from csv import DictReader,DictWriter
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'HDBLAST_SURFACE_FIELD_20261228'))
from surface import run

def histories():
    with (root.parent/'HDBLAST_INDUCED_EXPANSION_20261228'/'matches.csv').open() as f:
        lo,hi=[float(x['factor']) for x in DictReader(f)]
    for src,r in [('B',lo),('B',.91),('B',hi),('B',1.),('A',1.),('A',lo),('A',.91),('A',hi)]:
        out={}
        params=(0.,3.16e-9) if src=='A' else (200.,1.e-12)
        z=run(320,*params,modes=512,xi=1.e-4,threshold=.0055*r,end=.4,output=out)
        u,R=z['u'],z['R']
        assert z['F'][-1]==0 and np.all(np.diff(R)>0)
        b=sum(z[c]**2 for c in 'abcd')/(.0055*r)**2-1
        assert np.array_equal(b>0,z['F']>0)
        i=np.flatnonzero(b>0)[-1]
        assert 1<i<len(R)-2
        release=brentq(CubicSpline(u,b),u[i],u[i+1])
        val=lambda name:float(CubicSpline(u,z[name])(release))
        assert R[i]<=val('R')<=R[i+1] and val('R')<4<R[-1]
        a=out['spectrum']
        n=np.arange(1.,513.)
        E=float(n**3@a)
        assert np.isclose(E,z['E'][-1],rtol=1.e-12)
        row=dict(source=src,factor=r,last_on=R[i],first_off=R[i+1],release=val('R'),
                 u_release=release,tau_release=val('tau'),tau4=float(CubicSpline(R,z['tau'])(4.)),
                 R_final=R[-1],energy=E,particles=float(n**2@a))
        print(row,flush=True)
        yield row,a

def check(name,rows):
    path=root/name
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=DictWriter(f,rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,DictReader(f),strict=True):
            for k,v in a.items():
                if k=='source':
                    assert v==b[k]
                else:
                    assert np.isclose(v,float(b[k]),rtol=1.e-7,atol=2.e-13),(k,v,b[k])

if __name__=='__main__':
    assert __debug__
    history=[]
    levels=[]
    for row,a in histories():
        history.append(row)
        levels.extend(dict(source=row['source'],factor=row['factor'],n=n,occupation=v)
                      for n,v in enumerate(a,1))
    check('release_windows.csv',history)
    check('outgoing.csv',levels)
