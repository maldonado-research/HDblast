"""Reconstruct single-launch tensor snapshots on a common angular ruler."""
from math import factorial, pi
from pathlib import Path
from importlib.util import spec_from_file_location,module_from_spec
import numpy as np

HERE=Path(__file__).resolve().parent
PRIOR=HERE.parent/'HDBLAST_COMPACT_PULSE_20261214'
def load(name,where=HERE):
    spec=spec_from_file_location(name,where/(name+'.py'))
    module=module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
p=load('pulse',PRIOR)
T=.096
CLOCK=(.036,.096)
EPOCH=(0.,.030)
FAMILIES=((12,6),(6,2))
OFFSET=np.arange(-200,4401)*2.5e-6
# Numerical comparison window, relative to the angle reached by shell light.
# The outer side includes the full grid domain of influence for threshold runs (ratio 100).
STEP=2.5e-6

def grid(line,case,R,M):
    assert M%16==0
    return p.bg.background(line,case,R,np.linspace(0,T,2*M+1))

def build_drive(states,m):
    shell,_,t=states
    tau=t[::2]-t[0]
    a=shell[::2,0]
    u=np.clip(2*tau/.024-1,0,1)
    taper=(1-u)**6*(1+6*u+21*u**2+56*u**3+126*u**4+252*u**5)
    f=3*a**(-3.5)*taper*tau**m/factorial(m)
    return np.column_stack((f,f*tau/((m+1)*a)))

def profile(g,angle,d):
    # Coordinate at each source site relative to its own cap center.
    # The impulse is even. Include both positive and negative indices.
    trace=[]
    for block in np.array_split(angle,48):
        first=max(1-len(g),int(np.floor((min(block)-p.RHO)/d)))
        last=min(len(g),int(np.ceil((max(block)+p.RHO)/d))+1)
        k=np.arange(first,last)
        q=block[:,None]-k*d
        weights=p.profile(block[:,None],q)
        trace.append(np.einsum('akm,km->am',weights,g[abs(k)]))
    return np.concatenate(trace)[:,::-1]

def snapshots(step,states,M,power,m,start,ratio=100):
    p.P=power
    p.NORMAL=1/(4*pi*p.RHO**3*p.coeff(p.RHO))
    k0=5*M//16 if start else 0
    h=T/M
    d=ratio*h/199
    data=[x[2*k0:] for x in states]
    shell,c,t=data
    src=build_drive(data,m)
    if m==6:
        orig=p.drive((shell,c,t-t[0]))
        assert np.allclose(orig,src,rtol=2e-14,atol=0)
    g,limits=p.impulse(step,shell,c[::2],src,h,d)
    assert limits[2]>.018
    out=[]
    for i,j in enumerate((3*M//8-k0,M-k0)):
        L=CLOCK[i]-EPOCH[start]
        assert abs(j*h-L)<1e-14
        angle=L+p.RHO-OFFSET
        assert min(angle)>0
        H=profile(g[j],angle,d)/shell[2*j,0]**1.5
        assert np.isfinite(H).all()
        assert np.all(H[angle>p.RHO+2*(j-1)*d+1e-15]==0.)
        out.append(H)
    return np.stack(out)
