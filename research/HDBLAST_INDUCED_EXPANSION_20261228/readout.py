"""Test two other readouts at thresholds fitted to the expansion ratio only."""
from pathlib import Path
import sys,csv
import numpy as np
import jax
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from variation import build,inputs,cut


def test(cells):
    with (base/'matches.csv').open() as f:
        ratios=[float(row['factor']) for row in csv.DictReader(f)]
    xy,spring,seed,dt=inputs('B',cells,512)
    fn=build(cells,512,(3.5,3.75,4.))
    def run(x,s,w,t,c,v):
        y,ok=fn(x,s,w,t,c)
        return y[1]@v,(y,ok)
    run=jax.jit(jax.value_and_grad(run,has_aux=True))
    for factor in ratios:
        for i,name in [(0,'k'),(2,'m')]:
            (q,(y,ok)),g=run(xy,spring,seed,dt,cut*factor,np.eye(8)[i])
            y=np.asarray(y)
            assert ok[0]>=0 and ok[1]>0 and ok[2]<3.5 and ok[3]>4. and np.isfinite(y).all()
            sd=np.linalg.norm(g)/np.sqrt(2.)
            out=dict(cells=cells,threshold_factor=factor,quantity=name,B=float(q),sd_B=sd)
            print(out,flush=True)
            yield out


if __name__=='__main__':
    rows=[r for cells in (320,640) for r in test(cells)]
    path=base/'readout.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                if k=='quantity':
                    assert a[k]==b[k]
                else:
                    assert np.isclose(a[k],float(b[k]),atol=1.e-9,rtol=1.e-6)
    print('Intermediate radius checks passed')
