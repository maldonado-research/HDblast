"""Use the intensity at the closing gate, independent of the saved power ledger."""
from pathlib import Path
import csv, sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import simpson

here=Path(__file__).resolve().parent

def read(name):
    with (here/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def sample(cache,keys):
    out=[]
    x=np.linspace(0,1,129)
    for key in keys:
        with np.load(cache/(key+'.npz')) as f:
            d=f['d']
        ok=(d[:,23]>.02)&(d[:,23]<.064)
        fit=CubicSpline(d[ok,23],1+d[ok,9],extrapolate=False)
        for t,I in zip(x,fit(.026+.03*x)):
            out.append(dict(run=key,x=t,I=I))
    return out

def audit(rows,wall):
    errors=[]
    for key,w in wall.items():
        x,I=np.array([[float(r[k]) for k in ('x','I')] for r in rows if r['run']==key]).T
        assert np.array_equal(x,np.linspace(0,1,129)) and np.all(I>0)
        f=30*x*x*(1-x)**2*I**3
        fine=5*simpson(f,x=x)**(4/3)
        coarse=5*simpson(f[::2],x=x[::2])**(4/3)
        errors.append((abs(float(w['D'])-fine),abs(fine-coarse)))
    a,b=np.max(errors,axis=0)
    print('Loading integral vs stored energy',a,'and change on refinement',b)
    assert a<3e-5 and b<5e-5

def speed(results,paths):
    errors=[]
    for r in results:
        a=[row for row in paths if row['run']==r['run']]
        t,s,p=np.array([[float(row[k]) for k in ('t','s','p')] for row in a]).T
        # Independent quadrature of the clock rate over the full readout interval.
        end=CubicSpline(t,(.15*p)**(1/3)).integrate(0,float(r['T']))
        defects=abs(s-CubicSpline(t,(.15*p)**(1/3)).antiderivative()(t))
        errors.append((abs(end-.145),max(defects)))
    a,b=np.max(errors,axis=0)
    print('Clock integral vs stroke',a,'max at sampled nodes',b)
    assert a<2e-6 and b<2e-6

if __name__=='__main__':
    if not __debug__ or len(sys.argv)>3 or (len(sys.argv)==3 and sys.argv[2]!='--write'):
        raise SystemExit('python3 -IB verify.py [CACHE [--write]]')
    wall={r['run']:r for r in read('wall')}
    if len(sys.argv)>1:
        new=sample(Path(sys.argv[1]),wall)
        audit(new,wall)
        if len(sys.argv)==3:
            with (here/'loading.csv').open('w',newline='') as f:
                w=csv.DictWriter(f,fieldnames=list(new[0]),lineterminator='\n')
                w.writeheader()
                w.writerows(new)
        for saved,r in zip(read('loading'),new,strict=True):
            assert r['run']==saved['run'] and abs(float(saved['I'])-r['I'])<1.e-8
    audit(read('loading'),wall)
    speed(read('results'),read('path'))
