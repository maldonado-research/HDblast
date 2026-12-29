"""Work done by a laboratory switch on the conformal cylinder after R=4."""
from math import pi,ceil
import numpy as np
from scipy.fft import dst


def moments(wave,u):
    """Per-real-oscillator second moments in the n²-dimensional singlet."""
    a=wave.basis(u,True)
    for i,(_,v,e,f) in enumerate(wave.rad):
        n=i+1
        j=np.arange(len(e))
        c=a.reshape(-1,len(e),int(np.prod(wave.dims[i+1:])))
        w=(2*j+n*n/2)@np.sum(abs(c)**2,axis=(0,2))
        z=np.sqrt(j[1:]*(j[:-1]+n*n/2))@np.sum(c[:,:-1].conj()*c[:,1:],axis=(0,2))
        Q=(w+2*z.real)/(n*n*f)
        P=(w-2*z.real)*f/(n*n)
        C=2*z.imag/n**2
        assert Q*P-C*C>.25-1.e-9
        yield dict(n=n,Q=Q,P=P,C=C)


def ramp(wave,state,T,steps):
    """Symmetric composition with work from the momentum conjugate to time."""
    assert T>0 and steps>0
    n0=wave.N
    y2=wave.s
    qsum=np.zeros(wave.dims)
    for i,(q,v,e,f) in enumerate(wave.rad):
        qsum+=q.reshape([len(q) if i==k else 1 for k in range(wave.M)])
    qsum=qsum.ravel()
    levels=np.arange(1,wave.M+1)**2
    g=wave.g
    initial=np.sqrt(levels+g*g*y2[:,None])@levels
    alpha=1/(2-2**(1/3))
    dt=T/steps*np.array([alpha,1-2*alpha,alpha])
    tgrid=np.arange(steps)[:,None]*(T/steps)+np.cumsum(dt)-dt*.5
    ops=[]
    for h in (dt[0]/2,(dt[0]+dt[1])/2):
        radial=[(v.T*np.exp(-1j*h*e))@v for q,v,e,f in wave.rad]
        ops.append((np.exp(-1j*h*wave.t)[:,None],radial))

    def drift(a,j):
        phase,m=ops[j]
        a=dst(phase*dst(a,type=1,norm='ortho',axis=0),type=1,norm='ortho',axis=0)
        return wave.mix(a,m)

    # V(Y,q;g(t)) = V(Y,q;g0) + [Δ(g²) Y² Σq² - Σn² Δω_n]/2.
    u=state.astype(complex)
    work=0.
    for times in tgrid:
        u=drift(u,0)
        for j,(h,t) in enumerate(zip(dt,times)):
            x=pi*t/(2*T)
            g2=g*g*np.cos(x)**4
            dg2=-2*pi/T*g*g*np.cos(x)**3*np.sin(x)
            omega=np.sqrt(levels+g2*y2[:,None])
            V=wave.V+.5*((g2-g*g)*y2[:,None]*qsum+(initial-omega@levels)[:,None])
            w=abs(u)**2
            work+=.5*h*dg2*(y2@(w@qsum-.5*w.sum(axis=1)*((1/omega)@levels)))
            u*=np.exp((-1j*h)*V)
            u=drift(u,int(j<2))
    return u,work


def release(wave,state,key,stage,duration,density):
    T=duration/1000.
    start=wave.observe(state)
    steps=ceil(T*density)
    if T:
        u,work=ramp(wave,state,T,steps)
    else:
        u=state
        work=start['free']-start['chi']
    end=wave.observe(u)
    run=f'{key}_{duration}'
    out=[dict(run=run,stage=stage,**r) for r in moments(wave,u)]
    free=sum(r['n']**2*(r['P']+r['n']**2*r['Q']-r['n'])/2 for r in out)
    assert abs(free-end['free'])<1.e-8
    assert abs(np.linalg.norm(u)**2-1)<1.e-9
    # Ground offset convention changes from G to zero.
    W=work+wave.G
    H=start['H']
    defect=end['K']+free-H-W
    leading=np.linalg.svd(u,compute_uv=False)[0]**2
    summary=dict(run=run,stage=stage,T=T,steps=steps,H=H,K=end['K'],free=free,
                 W=W,raw=work,defect=defect,purity=end['purity'],top=leading)
    return summary,out,u
