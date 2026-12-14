"""Test frozen direct-grid filters on periodic angular sums."""
from math import pi
import numpy as np

CASES=(('0-16384',-.3),('1-16384',.3))
CUTS=(6144,12288,24576)

def angular(w,step,states,M,p,m,start):
    old=w.p
    old.P=p
    k0=5*M//16 if start else 0
    data=[x[2*k0:] for x in states]
    shell,c,t=data
    q=24
    n=np.arange(q,CUTS[-1]+1,q,dtype=float)
    src=np.tile(w.build_drive(data,m),(1,len(n)))
    L=w.T-w.EPOCH[start]
    fields=old.waves.solve(step,L,shell,c[::2],np.repeat(n*n-1,2),src).reshape(len(c[::2]),len(n),2)
    weights=old.coeff(old.RHO*n)/old.coeff(old.RHO)*q*n/(2*pi*pi)
    ans=np.empty((len(CUTS),2,len(w.OFFSET)))
    for j,index in enumerate((3*M//8-k0,M-k0)):
        duration=w.CLOCK[j]-w.EPOCH[start]
        alpha=duration+old.RHO-w.OFFSET
        assert min(alpha)>0 and max(alpha)+old.RHO+1.001*duration<2*pi/q
        U=weights[:,None]*fields[index]/shell[2*index,0]**1.5
        terms=[[] for _ in CUTS]
        for a in np.array_split(alpha,24):
            phase=a[:,None]*n
            trig=[np.sin(phase),np.cos(phase)]
            for ell,cut in enumerate(CUTS):
                t=cut//q
                D=[trig[k%2][:,:t]@(((-1)**(k//2)*n[:t]**k)[:,None]*U[:t]) for k in range(5)]
                terms[ell].append(np.linalg.norm(old.apply(a[:,None],D).diagonal(axis1=1,axis2=2),axis=1))
        for i,z in enumerate(terms):
            ans[i,j]=np.concatenate(z)
    assert np.isfinite(ans).all()
    return ans

def test(w,readings,unit,step,line,case,R,p,m,values,gaps):
    # No new fit directions. Reuse the original reference and its five variations.
    filt=w.load("filter_test")
    results=[]
    def pair(X,j,g):
        def base(i,d):
            return unit(readings(w,X[i,j],d))
        return np.concatenate([base(0,-g),base(1,g)])/np.sqrt(2)
    for M in (1280,1920):
        states=w.grid(line,case,R,M)
        trial=np.stack([angular(w,step,states,M,p,m,i) for i in (0,1)],axis=1)
        for j,g in enumerate(gaps):
            for fixed in ((False,True) if j==0 else (True,)):
                d=gaps[-1] if fixed else g
                pairs={k:(pair(X,j,0.),pair(X,j,d)) for k,X in values.items()
                       if k in ('480','640','960','480b','640b','960b')}
                for n in (0,5):
                    normal,mid,margin=filt.train(pairs,n,True)
                    for cut,X in zip(CUTS,trial):
                        v,u=pair(X,j,0.),pair(X,j,d)
                        a,b=normal@(v-mid),normal@(mid-u)
                        results.append(dict(case=case,R=R,p=p,m=m,clock=w.CLOCK[j],fixed=int(fixed),
                                            removed=n,M=M,cut=cut,gap=g,rival_gap=g-2*d,
                                            same_margin=a,swapped_margin=b,worst_relative=min(a,b)/margin,
                                            both_correct=int(min(a,b)>0)))
    return results
