"""Integer tensor degrees of two compact source designs. No periodic thinning."""
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
from math import pi
import numpy as np
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
DETECT=HERE.parent/'HDBLAST_FRONT_DETECTION_20261214'
def load(name,base=HERE):
    spec=spec_from_file_location(name,base/(name+'.py'))
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

w=load('profiles',DETECT)
design=load('design',DETECT)
CASE='0-16384'
R=-.3
N=3072
V=2*pi*pi
CLOCK=(.036,.048,.072,.096)
n=np.arange(3,N+1,dtype=float)
d=n*n-4

def trace(step,states,M,start,m,method):
    k0=start*5*M//16
    shell,c,t=[x[2*k0:] for x in states]
    src=w.build_drive((shell,c,t),m)
    rows=np.rint(np.array(CLOCK)*M/w.T).astype(int)-k0
    assert min(rows)>0 and rows[-1]==M-k0
    if method=='angular':
        h=w.T/M
        spacing=100*h/199
        green,check=w.p.impulse(step,shell,c[::2],src,h,spacing)
        assert check[2]>.018
        data=green[rows]
        k=np.arange(1,data.shape[1])
        # The transfer at angular wavenumber n is the cosine transform
        # of the even discrete impulse. The central cell occurs once.
        def block(freq):
            U=2*np.cos(spacing*freq[:,None]*k[None,:])
            return data[:,0:1,:]+U@data[:,1:,:]
        answer=np.concatenate([block(b) for b in np.array_split(n,16)],axis=1)
    elif method=='radial':
        # The older implicit radial algorithm integrates each degree.
        def block(freq):
            lam=np.repeat(freq*freq-1,2)
            sol=w.p.waves.solve(step,w.T-w.EPOCH[start],shell,c[::2],lam,np.tile(src,(1,len(freq))))
            return sol[rows].reshape(len(rows),len(freq),2)
        answer=np.concatenate([block(b) for b in np.array_split(n,12)],axis=1)
    else:
        raise ValueError(method)
    answer/=shell[2*rows,0,None,None]**1.5
    answer[:,:,1]*=n
    return answer

def fields(step,states,M,p,m,method):
    out=[]
    shape=design.A(p,n*design.R)/design.A(p,design.R)
    D=shape*n*(n*n-1)/2
    for start in (0,1):
        k=5*M//8*start
        tau=states[2][k:]
        q=design.normalization(p,m,tau-tau[0],states[0][k:,0])
        U=trace(step,states,M,start,m,method)
        out.append(U*D[None,:,None]*q)
    return np.array(out)

def spectra(U):
    # V^{-1} times degree-summed variances H:H, for a single handedness.
    a,b=U[...,0],U[...,1]
    factor=d/(5*V**2)
    return np.stack([factor*(a+b)**2,factor*(a-b)**2],axis=-1)

def compute(U):
    powers=[dict(p=p,n=int(i),positive=z[0],negative=z[1]) for p in (12,6)
            for i,z in zip(n,spectra(U[p,'angular',1920])[0,-1])]
    window=[]
    for (p,method,M),pair in sorted(U.items()):
        watts=spectra(pair)
        for j in (0,1):
            for i,clk in enumerate(CLOCK):
                W=watts[j,i]
                total=W.sum()
                q=np.searchsorted(np.cumsum(W.sum(axis=1)),total*np.array([.1,.5,.9,.99]))+3
                assert 3<q[0]<q[1]<q[2]<q[3]<N
                window.append(dict(p=p,method=method,M=M,launch=w.EPOCH[j],clock=clk,
                                  power=total,asymmetry=(W[:,0]-W[:,1]).sum()/total,
                                  n10=int(q[0]),n50=int(q[1]),n90=int(q[2]),n99=int(q[3])))
    comparison=[]
    for p in (12,6):
        for M in (480,960,1920):
            a,b=(spectra(U[p,key,M]) for key in ('angular','radial'))
            def summed(x):
                return x.sum(axis=(-1,-2))
            dl1=summed(abs(a-b))/summed(a)
            delta=abs(summed(a-b))/summed(a)
            comparison.append(dict(p=p,M=M,max_total=delta.max(),max_absolute=dl1.max(),
                              launch0_last=dl1[0,-1]))
    return dict(powers=powers,window=window,comparison=comparison,mixture=mixing(U))

def run():
    line=w.p.bg.read_line()
    U={}
    with TemporaryDirectory() as tmp:
        steps={'angular':w.p.build(tmp),'radial':w.p.waves.build(tmp)}
        for M in (480,960,1920):
            states=w.grid(line,CASE,R,M)
            for p,m in w.FAMILIES:
                for method,step in steps.items():
                    print("Computing",M,p,method,flush=True)
                    U[p,method,M]=fields(step,states,M,p,m,method)
    return compute(U)

def mixing(U):
    from scipy.linalg import eigvalsh
    K=np.array([[0,.6,0,0],[.6,0,0,0],[0,0,0,-.2],[0,0,-.2,0]])
    table=[]
    for p in (12,6):
        for method in ('angular','radial'):
            A=U[p,method,1920].transpose(2,1,0,3).reshape(len(n),4,4)
            for order in [100,512,1000,1512,2000]:
                X=A[order-3]
                X=X/np.linalg.norm(X)
                S=X@X.T
                D=X@K@X.T
                k=np.linalg.cond(X)
                assert k<2e5
                assert np.min(np.linalg.eigvalsh(S-D))>0 and np.min(np.linalg.eigvalsh(S+D))>0
                vals=eigvalsh(D,S)
                assert np.max(np.abs(vals-np.array([-.6,-.2,.2,.6])))<1e-5
                altered=eigvalsh(D,S+1.e-5*np.eye(4))
                assert max(abs(altered))<.6
                table.append(dict(p=p,method=method,n=order,condition=k,
                                  min_clean=vals[0],max_clean=vals[-1],
                                  min_with_floor=altered[0],max_with_floor=altered[-1]))
    return table
