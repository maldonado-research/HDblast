"""Test sensitivity to the receiver of the B pulse."""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.optimize import minimize_scalar
import jax
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from variation import build,inputs,cut


def search():
    radii=(3.5,3.75,4.)
    with (root/'pairs.csv').open() as f:
        table={x['quantity']:x for x in csv.DictReader(f)
               if (x['cells'],x['modes'],x['refine'])==('320','512','1')}
    target=float(table['shape']['A'])
    fn=jax.jit(build(320,512,radii))
    args=inputs('B',320,512)
    records={}
    def evaluate(r):
        if r in records:
            return records[r]
        y,stats=fn(*args,cut*r)
        a,b,c,d=stats
        y=np.asarray(y)
        assert a>=0 and b>0 and c<min(radii)<max(radii)<d and np.isfinite(y).all()
        k=y[:,0]
        shape=100*(k[2]/k[0]-1)
        row=dict(factor=r,shape=shape,residual=shape-target,k35=k[0],k375=k[1],k4=k[2],
                 rho375=y[1,1],m375=y[1,2],rhoq375=y[1,3],max_k_defect=max(abs(y[:,5])))
        print(r,shape,shape-target,k[1],y[1,3],flush=True)
        records[r]=row
        return row
    grid=np.r_[np.linspace(.80,.88,5),np.linspace(.882,.94,30),.95,1.,1.1]
    coarse=[evaluate(v) for v in grid]
    i=np.argmin([abs(x['residual']) for x in coarse])
    assert 0<i<len(coarse)-1
    opt=minimize_scalar(lambda v:abs(evaluate(v)['residual']),method='bounded',
                        bounds=(grid[i-1],grid[i+1]),options=dict(xatol=1.e-7))
    assert opt.success
    best=evaluate(opt.x)
    print('Closest tested factor',opt.x,'residual',best['residual'])
    return coarse+[best]

if __name__=='__main__':
    rows=search()
    path=root/'threshold.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for x,y in zip(rows,csv.DictReader(f),strict=True):
            for k in x:
                assert np.isclose(x[k],float(y[k]),atol=1.e-9,rtol=1.e-6)
    print('Verified the threshold search')
