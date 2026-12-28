"""Recompute B response at both fitted thresholds and at the reference threshold."""
from pathlib import Path
import sys,csv
import numpy as np
import jax
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from variation import build,inputs,cut


def test(cells,src='B',modes=512):
    with (base/'matches.csv').open() as f:
        ratios=[float(row['factor']) for row in csv.DictReader(f)]
    radii=(3.5,3.75,4.)
    xy,spring,seed,dt=inputs(src,cells,modes)
    fn=build(cells,modes,radii)
    def run(x,s,w,t,c):
        y,ok=fn(x,s,w,t,c)
        return 100*(y[2,0]/y[0,0]-1),(y,ok)
    run=jax.jit(jax.value_and_grad(run,has_aux=True))
    for factor in (ratios+[1.] if src=='B' and modes==512 else ratios):
        (q,(y,ok)),g=run(xy,spring,seed,dt,cut*factor)
        y=np.asarray(y)
        assert ok[0]>=0 and ok[1]>0 and ok[2]<3.5 and ok[3]>4. and np.isfinite(y).all()
        sd=np.linalg.norm(g)/np.sqrt(2.)
        out=dict(cells=cells,threshold_factor=factor,shape=float(q),sd=sd,
                 k375=y[1,0],m375=y[1,2],rhoq375=y[1,3],kdef=max(abs(y[:,5])))
        print(out,flush=True)
        yield out


if __name__=='__main__':
    rows=[r for cells in (320,640) for r in test(cells)]
    path=base/'retune.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-9,rtol=1.e-6)
    print('Direct comparison of response at two thresholds passed')
