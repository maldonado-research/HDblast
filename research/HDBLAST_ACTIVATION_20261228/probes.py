"""Physical one-sided diagonal and paired squeeze checks of the adjoint."""
from pathlib import Path
import sys,numpy as np
import jax
import jax.numpy as j
sys.path.insert(0,str(Path(__file__).resolve().parent))
from paths import build,cut,inputs
from grazing import event,roots,cubic,valley,write

def run(out,c=320,m=512):
    _,s,w,d=inputs('B',c,m)
    model=jax.jit(build(c,m))
    r=float(np.load(out/f'critical_{c}_{m}_1.npz')['r'])
    zero=j.zeros((3,m))
    rows=[]
    for label,factor in [('fold',r),('nominal',1.)]:
        def observe(x):
            a,ok=model(x,s,w,d,cut*factor)
            y=np.asarray(a)
            dt=np.asarray(d)
            assert min(ok)>=0 and np.isfinite(y).all() and np.diff(y[:,0]).min()>0
            if label=='fold':
                result=[valley(y,dt)[2]]
            else:
                result=[event(y,dt,pt)['R'] for pt in roots(cubic(y,dt))]
                assert len(result)==4
            return np.array([*result,y[-1,10]])
        base=observe(zero)
        for row,n,h in [(0,10,1.e-4),(1,10,1.e-4),(2,10,1.e-5),(2,200,1.e-9)]:
            def method(step):
                f=lambda k:observe(zero.at[row,n-1].set(step*k))
                if row==2:
                    return (4*(f(1)-base)-(f(2)-base))/(2*step)
                return (f(1)-f(-1))/(2*step)
            a,b=method(h),method(h/2)
            for i,(u,v) in enumerate(zip(a,b)):
                rows.append(dict(label=label,i=i,axis=row,level=n,h=h,coarse=u,fine=v))
            print(label,row,n,b,flush=True)
    write(out/'probes.csv',rows)

if __name__=='__main__':
    run(Path(sys.argv[1]))
