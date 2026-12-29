"""Iterate the shell and the joint state to agreement on [2,4]."""
import csv
import sys
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from wall import jax,build,inputs,fields
from state import System

root=Path(__file__).resolve().parent
grids={
    'base':(320,191,7.,(32,),384),
    'space':(320,319,8.,(56,),384),
    'time':(320,191,7.,(32,),768),
    'radial':(640,191,7.,(32,),384),
    'box':(320,255,9.,(32,),384),
    'pairs':(320,191,7.,(56,),384),
    'two':(320,127,6.,(12,8),256),
    'wide':(320,255,8.,(30,18),384),
    'larger':(320,191,7.,(20,12),384)
}


@lru_cache(None)
def solver(cells):
    return jax.jit(build(cells))


def entanglement(u,label,stage):
    rho=u@u.conj().T if u.shape[0]<u.shape[1] else u.conj().T@u
    ev=np.linalg.eigvalsh(rho)[::-1]
    assert ev[-1]>-1.e-11
    return [dict(run=label,stage=stage,i=i,value=max(0.,v)) for i,v in enumerate(ev)]


def one(src,g,b,tag):
    cells,N,L,dims,steps=grids[tag]
    label=f'{src}{g}b{b}_{tag}'
    wave=System(g,N,L,dims).ground()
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
    return [summary],pulse,passes,sch


cases=[('B',g,b,'base') for g,b in [(10,1),(6,1),(3,1),(1,1),(0,1),(10,0),(0,0)]]
cases+=[('B',g,1,t) for t in ('space','time','radial') for g in (10,6,1)]
cases+=[('B',10,1,t) for t in ('box','pairs')]
cases+=[('B',g,b,'two') for g,b in [(10,1),(6,1),(3,1),(1,1),(10,0)]]
cases+=[('B',g,1,'larger') for g in (10,6)]
cases+=[('A',g,b,'base') for g,b in [(10,1),(6,1),(10,0)]]
cases+=[('B',g,0,t) for t in ('space','time','radial') for g in (0,10)]
cases+=[('B',10,0,'larger')]
cases+=[('B',g,0,'base') for g in (1,3,6)]
cases+=[('B',10,b,'wide') for b in (1,0)]
names=['results','pulses','passes','schmidt']


def save(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,rows[0],lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def run():
    out=[[] for k in names]
    for case in cases:
        for z,a in zip(out,one(*case),strict=True):
            z.extend(a)
    for k,rows in zip(names,out):
        path=root/(k+'.csv')
        if '--write' in sys.argv:
            save(path,rows)
        else:
            with path.open() as f:
                old=list(csv.DictReader(f))
            for a,b in zip(rows,old,strict=True):
                assert a.keys()==b.keys()
                for key,val in a.items():
                    if isinstance(val,str):
                        assert val==b[key]
                    else:
                        np.testing.assert_allclose(val,float(b[key]),rtol=1e-5,atol=5e-8)
        print(k,len(rows))


if __name__=='__main__':
    run()
