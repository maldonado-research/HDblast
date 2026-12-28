"""Retarded influence coefficients at transverse events or one minimum."""
import sys
from pathlib import Path
import numpy as np
import jax
import jax.numpy as j
sys.path.insert(0,str(Path(__file__).resolve().parent))
from grazing import valley,event,roots,cubic
from paths import cases,inputs,build,cut

def weights(y,dt,critical):
    # output derivative as a linear functional of accepted states
    events=[valley(y,dt)[:2]] if critical else roots(cubic(y,dt))
    assert critical or len(events) in (2,4)
    cot=np.zeros((len(events)+1,*y.shape))
    cot[-1,-1,10]=1
    for k,(i,t) in enumerate(events):
        point=event(y,dt,(i,t))
        a=t*t*(3-2*t)
        b=[dt[i]*t*(1-t)**2,-dt[i]*t*t*(1-t)]
        def add(col,der,w):
            cot[k,i:i+2,col]=np.array([1-a,a])*w
            cot[k,i:i+2,der]=np.array(b)*w
        if critical:
            add(9,11,1.)
        else:
            assert abs(point['vX'])>1.
            add(0,12,1.)
            add(9,11,-point['vR']/point['vX'])
    return cot

def prepare(c,m):
    model=build(c,m)
    def reverse(x,s,w,dt,h,cot):
        y,pull,ok=jax.vjp(lambda a:model(a,s,w,dt,h),x,has_aux=True)
        return y,pull(cot)[0],ok
    return jax.jit(model),jax.jit(reverse)

def run(c,m,refine,out,keys):
    model,reverse=prepare(c,m)
    for key in keys:
        src,label=key.split('_')
        crit=label=='fold'
        _,s,w,d=inputs(src,c,m,refine)
        x=j.zeros((3,m))
        r=float(np.load(out/f'critical_{c}_{m}_{refine}.npz')['r']) if crit else cases[label]
        args=(x,s,w,d,r*cut)
        y,ok=model(*args)
        y=np.asarray(y)
        assert min(ok)>=0 and np.min(np.diff(y[:,0]))>0 and np.isfinite(y).all()
        dt=np.asarray(d)
        if crit:
            assert abs(valley(y,dt)[2])<2.e-10
        tag=f'{key}_{c}_{m}_{refine}'
        np.savez(out/f'run_{tag}.npz',y=y,dt=dt,r=r)
        gs=[]
        for i,cot in enumerate(weights(y,dt,crit)):
            check,g,ok=map(np.asarray,reverse(*args,cot))
            assert np.max(abs(check-y))<1.e-9 and ok.min()>=0 and np.isfinite(g).all()
            gs.append(g)
            print(tag,i,'level ten',g[:,9],'sd',np.linalg.norm(g[:2])/np.sqrt(2),flush=True)
        np.save(out/f'grad_{tag}.npy',gs)
if __name__=='__main__':
    c,m,refine,out,*keys=sys.argv[1:]
    run(int(c),int(m),int(refine),Path(out),keys)
