"""Recover mode ratios at common radius 4 from a late, free branch."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import jax
sys.path.insert(0,str(Path(__file__).resolve().parent))
from paths import cases,inputs,build,cut
from grazing import write,roots,cubic,event

def run(c,m,step,out):
    fn=jax.jit(build(c,m,True))
    n=np.arange(1,m+1,dtype=float)
    levels=[]
    states=[]
    for src in 'BA':
        args=inputs(src,c,m,step)
        dt=np.asarray(args[-1])
        u=np.r_[0.,np.cumsum(dt)]
        for case,r in cases.items():
            y,ok,ratio=map(np.asarray,fn(*args,cut*r))
            assert min(ok)>=0 and np.diff(y[:,0]).min()>0 and np.isfinite(y).all()
            a=ratio[0]+1j*ratio[1]
            events=[event(y,dt,idx) for idx in roots(cubic(y,dt))]
            assert events[-1]['R']<4<y[-1,0] and y[-1,9]<0
            i=np.searchsorted(y[:,0],4)-1
            step4=brentq(CubicSpline(u,y[:,0]-4),u[i],u[i+1])
            eta=CubicSpline(u,y[:,13]/y[:,0]).integrate(step4,u[-1])
            assert eta>0
            z=a*np.exp(-2j*n*eta)
            E=n**3@(abs(z)**2/(1-abs(z)**2))
            assert np.isclose(E,y[-1,10],rtol=1.e-11)
            q=dict(src=src,case=case,r=r)
            states.append(dict(**q,end=y[-1,0],E=E,eta=eta,release=events[-1]['R'],
                               kdef=max(abs(y[:,6])),work=max(abs(y[:,8]))))
            for j,b in enumerate(z):
                levels.append(dict(**q,n=j+1,x=b.real,y=b.imag))
            print(c,m,step,src,case,eta,E,flush=True)
    write(out/f'phases_{c}_{m}_{step}.csv',levels)
    write(out/f'release_{c}_{m}_{step}.csv',states)
if __name__=='__main__':
    c,m,step,out=sys.argv[1:]
    run(int(c),int(m),int(step),Path(out))
