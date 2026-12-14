"""Continue the post-contact reduced backgrounds to the first return interval."""
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
MASS=0.08

def read_line():
    path=ROOT/'HDBLAST_FINITE_CHANNEL_20261213'/'line.py'
    assert sha256(path.read_bytes()).hexdigest()=='f626afb024cd07631112ac58690e9674b0a4d245191b65a671bac8768fa95ce6'
    spec=spec_from_file_location('line',path)
    line=module_from_spec(spec)
    spec.loader.exec_module(line)
    line.inputs=line.load(ROOT)
    line.a0=line.inputs['0-16384']['first_state'][0]
    assert line.Z==1 and line.DELAY==2
    return line

def background(line,case,R,x,fine=True,geometry=False):
    """Use the same intervals as rays.py, extended through s=3.91."""
    pre,drive=line.pulse(case,fine)
    cut=pre[7,-1]
    y=pre[:,-1].copy()
    y[7]=0
    grids=(pre[7],np.linspace(cut,.05,2001 if fine else 1001),
           np.linspace(.05,2.,4001 if fine else 2001))
    steps=(cut/192,.0002,.02)
    old=[line.record(pre[7],pre,MASS,drive,None,0)[0]]
    for nodes,step in zip(grids[1:],steps[1:]):
        sol=line.interval(y,MASS,None,0,nodes[0],nodes[-1],step,fine)
        assert not sol.status
        y=sol.y[:,-1]
        old.append(line.record(nodes,sol.sol(nodes),MASS,0,None,0)[0])
    for nodes,step,echo in zip(grids,steps,old):
        sol=line.interval(y,MASS,echo,R,nodes[0],min(nodes[-1],1.91),step,fine)
        assert not sol.status
        y=sol.y[:,-1]
    s=1.4+line.a0*x
    assert sol.t[0]<=min(s) and max(s)<=sol.t[-1]
    n,H,phi,u,rho,mass,E,t,_=sol.sol(s)
    a=line.a0*np.exp(n)
    e=np.array([line.potential(p,MASS)[0] for p in phi])+.5*u*u+rho
    B=1+e-H
    M=a**4*(H**2+a**-2-e*(2+e))
    assert np.max(abs(M-mass))<1e-8 and np.max(abs(e-E))<1e-11
    assert np.min(B)>1 and np.min(a)>4.56 and np.min(M)>9.4 and np.min(rho)>0
    if geometry:
        return np.stack((1/a,B,M,a*(3*u*u+4*rho),H),axis=1)
    return np.stack((a,B,M),axis=1),1.5*a*(1+e),t-t[0]
