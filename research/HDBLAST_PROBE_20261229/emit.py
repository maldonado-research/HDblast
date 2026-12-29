"""Iterate the shell and the joint state to agreement on [2,4]."""
import csv
import sys
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from tower import Tower,Rebased
from wall import jax,build,inputs,fields

root=Path(__file__).resolve().parent
grids={
    'adapt':(320,95,5.25,(12,9,9),192),
    'large':(320,127,6.,(16,12,12),256),
    'full':(320,127,6.,(18,14,16),256),
    'three':(320,95,5.25,(12,9,9),192),
    'thin':(320,95,5.25,(12,9,6),192),
    'thick':(320,95,5.25,(12,9,12),192),
    'refine':(320,127,6.,(16,12,10),256),
    'deep':(320,95,5.25,(12,9,18),192),
    'long':(320,95,5.25,(12,9,24),192),
    'time':(320,95,5.25,(12,9,9),384),
    'mesh':(640,95,5.25,(12,9,9),192),
    'five':(320,191,7.,(20,12),384),
    'one':(320,191,7.,(32,),384)
}


@lru_cache(None)
def solver(cells):
    return jax.jit(build(cells))


def entanglement(u,label,stage):
    rho=u@u.conj().T if u.shape[0]<u.shape[1] else u.conj().T@u
    ev=np.linalg.eigvalsh(rho)[::-1]
    assert ev[-1]>-1.e-11
    return [dict(run=label,stage=stage,i=i,value=max(0.,v)) for i,v in enumerate(ev)]


def system(tag,g):
    cells,N,L,dims,steps=grids[tag]
    cls=Rebased if tag in ('adapt','large','full') else Tower
    return cls(g,N,L,dims)


def one(src,g,b,tag):
    cells,N,L,dims,steps=grids[tag]
    label=f'{src}{g}b{b}_{tag}'
    wave=system(tag,g).ground()
    ini=wave.observe(wave.u)
    args=inputs(src,cells)
    step=.462/steps
    tab=np.repeat([[0.,ini['Y2'],0.]],steps+1,axis=0)
    passes=[]
    for i in range(12):
        data,safe=map(np.asarray,solver(cells)(*args,float(b),tab,step))
        assert np.all(np.isfinite(data)) and min(safe)>=-1.e-12 and safe[-1]>0
        eta=data[:,10]
        X=CubicSpline(eta,data[:,9])
        R=CubicSpline(eta,data[:,0])
        end=CubicSpline(data[:,0],eta)(4.).item()
        t=np.linspace(0.,end,steps+1)
        F=lambda t: np.maximum(X(t),0.)**3
        kap=lambda t: R(t)**2*F(t)
        assert max(X(eta[eta>=end]))<0
        u,ans=wave.advance(end,kap,lambda t:b*R(t),steps)
        change=np.max(abs(tab-ans[:,:3]))
        passes.append(dict(run=label,iteration=i+1,change=change,
                           eta=end,H=ans[-1,2],work=max(abs(data[:,19]))))
        print(label, i+1, change, ans[-1,2],passes[-1]['work'],flush=True)
        if change<1.e-8 and abs(end-step*steps)<1.e-10:
            break
        tab=ans[:,:3]
        step=end/steps
    else:
        raise RuntimeError('Failed feedback iteration')
    final=wave.observe(u)
    assert max(abs(ans[:,3]))<1.e-9
    j=np.searchsorted(data[:,0],4.)
    row=CubicSpline(data[:,0],data)(4.)
    summary=dict(run=label,src=src,g=g,b=b,M=len(dims),tag=tag,G=wave.G,
                 **final,**{k+'0':ini[k] for k in ('K','chi','free','Y2','Y4','purity')},
                 eta=end,cells=cells,N=N,L=L,steps=steps,residual=wave.resid,norm=max(abs(ans[:,3])),
                 k4=row[1],rho4=row[2],m4=row[3],Wtrace=row[13],Wr=row[14],
                 inward=row[15],outward=row[16],pdv=row[17],peak=max(data[:j,11]),
                 **{fields[k]:max(abs(data[:j+1,k])) for k in (6,7,8,18,19)})
    pulse=[]
    for a,r,f,v in zip(t,R(t),F(t),ans,strict=True):
        pulse.append(dict(run=label,R=r,eta=a,F=f,mean=v[0],Y2=v[1],H0=v[2]))
    sch=entanglement(wave.u,label,'ground')+entanglement(u,label,'final')
    return wave,u,([summary],pulse,passes,sch)


names=['results','pulses','passes','schmidt']


def save(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
