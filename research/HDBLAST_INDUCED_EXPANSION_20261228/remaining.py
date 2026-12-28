"""Finish the fine-grid covariance comparison with a batched reverse pass."""
from pathlib import Path
import sys,csv
import numpy as np
import jax
import jax.numpy as j
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from variation import build,inputs,cut
settings=(.905,.94,.95,.975,1.025,1.05,1.10)


def test(grid):
    xy,spring,seed,dt=inputs('B',640,512)
    fn=build(640,512,(3.5,3.75,4.))
    def run(x,s,w,t,c):
        y,ok=fn(x,s,w,t,c)
        v=j.stack((100*(y[2,0]/y[0,0]-1),300*y[1,0],y[1,2]))
        return v,(y,ok)
    solve=jax.jit(jax.jacrev(run,has_aux=True))
    for factor in grid:
        G,(y,ok)=solve(xy,spring,seed,dt,cut*factor)
        y=np.asarray(y)
        assert ok[0]>=0 and ok[1]>0 and ok[2]<3.5 and ok[3]>4. and np.isfinite(G).all()
        G=np.asarray(G).reshape(3,-1)
        cov=G@G.T/2
        out=dict(cells=640,threshold_factor=factor,shape=100*(y[2,0]/y[0,0]-1),
                 k375=y[1,0],m375=y[1,2],kdef=max(abs(y[:,5])),
                 **{k:v for k,v in zip(('pp','pk','pm','kk','km','mm'),cov[np.triu_indices(3)])})
        print(out,flush=True)
        yield out


if __name__=='__main__':
    rows=list(test(settings))
    path=base/'remaining.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-10,rtol=1.e-6)
    print('Remaining fine-grid covariances checked')
