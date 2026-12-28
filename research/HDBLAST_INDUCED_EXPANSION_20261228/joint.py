"""Cross-covariances evaluated from three gradients at the fitted B settings."""
from pathlib import Path
import sys,csv
import numpy as np
import jax
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from variation import build,inputs,cut


def test(cells,grid=None):
    with (base/'matches.csv').open() as f:
        ratios=[float(row['factor']) for row in csv.DictReader(f)]
    if grid is not None:
        ratios=list(grid)
    xy,spring,seed,dt=inputs('B',cells,512)
    fn=build(cells,512,(3.5,3.75,4.))
    def run(x,s,w,t,c,v):
        y,ok=fn(x,s,w,t,c)
        vec=jax.numpy.stack((100*(y[2,0]/y[0,0]-1),300*y[1,0],y[1,2]))
        return v@vec,ok
    run=jax.jit(jax.value_and_grad(run,has_aux=True))
    for factor in ratios:
        vectors=[]
        for i in range(3):
            (q,ok),g=run(xy,spring,seed,dt,cut*factor,np.eye(3)[i])
            assert ok[0]>=0 and ok[1]>0 and ok[2]<3.5 and ok[3]>4. and np.isfinite(g).all()
            vectors.append(np.array(g).ravel())
        G=np.array(vectors)
        cov=G@G.T/2
        out=dict(cells=cells,threshold_factor=factor,
                 **{k:v for k,v in zip(('pp','pk','pm','kk','km','mm'),cov[np.triu_indices(3)])})
        print(out,flush=True)
        yield out


if __name__=='__main__':
    rows=[r for cells in (320,640) for r in test(cells)]
    path=base/'joint.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-10,rtol=1.e-6)
    print('B covariances checked')
