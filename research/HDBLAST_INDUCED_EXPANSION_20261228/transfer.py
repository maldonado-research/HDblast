"""Apply a frozen joint readout to new B settings outside the three design cases."""
from pathlib import Path
import sys,csv
import numpy as np
import jax
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base))
from variation import build,inputs,cut

weights=(-.44403989952814527,-1.,-.5959099473610584)
grid=(.9,.905,.91,.915,.92,.93,.94,.95,.975,1.025,1.05,1.10)


def test(cells,settings=grid):
    xy,spring,seed,dt=inputs('B',cells,512)
    fn=build(cells,512,(3.5,3.75,4.))
    def run(x,s,w,t,c):
        y,ok=fn(x,s,w,t,c)
        P=100*(y[2,0]/y[0,0]-1)
        return weights[0]*P+weights[1]*300*y[1,0]+weights[2]*y[1,2],(y,ok)
    run=jax.jit(jax.value_and_grad(run,has_aux=True))
    for factor in settings:
        (q,(y,ok)),g=run(xy,spring,seed,dt,cut*factor)
        y=np.asarray(y)
        assert ok[0]>=0 and ok[1]>0 and ok[2]<3.5 and ok[3]>4. and np.isfinite(y).all()
        sd=np.linalg.norm(g)/np.sqrt(2.)
        out=dict(cells=cells,threshold_factor=factor,shape=100*(y[2,0]/y[0,0]-1),
                 k375=y[1,0],m375=y[1,2],score=float(q),sd=sd,kdef=max(abs(y[:,5])))
        print(out,flush=True)
        yield out


if __name__=='__main__':
    rows=list(test(320))
    path=base/'transfer.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k in a:
                assert np.isclose(a[k],float(b[k]),atol=1.e-9,rtol=1.e-6)
    print('Frozen readout checked')
