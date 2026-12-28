"""Resolve each sign change in the saved scan, then freeze both receiver choices."""
from pathlib import Path
import csv, sys
import numpy as np
from scipy.optimize import brentq
import jax
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from variation import build,inputs,cut


def test():
    with (base/'pairs.csv').open() as f:
        target,=[float(x['A']) for x in csv.DictReader(f)
                 if (x['quantity'],x['cells'],x['modes'],x['refine'])==('shape','320','512','1')]
    with (base/'threshold.csv').open() as f:
        grid=list(csv.DictReader(f))[:-1]
    v=[(float(x['factor']),float(x['residual'])) for x in grid]
    pairs=[(a,c) for (a,b),(c,d) in zip(v,v[1:]) if b*d<0]
    assert len(pairs)==2
    fn=jax.jit(build(320,512,(3.5,3.75,4.)))
    args=inputs('B',320,512)
    def observe(r):
        y,ok=fn(*args,cut*r)
        y=np.asarray(y)
        assert ok[0]>=0 and ok[1]>0 and ok[2]<3.5 and ok[3]>4. and np.isfinite(y).all()
        return y
    def objective(r):
        y=observe(r)
        return 100*(y[2,0]/y[0,0]-1)-target
    for lo,hi in pairs:
        r=brentq(objective,lo,hi,xtol=1.e-10)
        y=observe(r)
        err=objective(r)
        assert abs(err)<1.e-8
        print(lo,hi,r,err,flush=True)
        yield dict(lo=lo,hi=hi,factor=r,residual=err,k35=y[0,0],k375=y[1,0],
                   k4=y[2,0],rho375=y[1,1],m375=y[1,2],rhoq375=y[1,3])


if __name__=='__main__':
    pairs=list(test())
    path=base/'matches.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,pairs[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(pairs)
    with path.open() as f:
        for a,b in zip(pairs,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-9,rtol=1.e-6)
    print('Both brackets matched')
