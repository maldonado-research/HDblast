"""Run the incoming-wave calculation with continuous loading through a common clock threshold."""
from pathlib import Path
import sys
from functools import lru_cache
from time import monotonic
import numpy as np
from scipy.interpolate import CubicSpline
here = Path(__file__).resolve().parent
sys.path[:0] = [str(here),str(here.parent/'HDBLAST_ACTIVE_20261230')]
from bulk import jax, build, fields, inputs, data as emitter
from launch import Four, Shifted, grids, save

scale = 5.
gate = .640
stroke = .145
cases = ('disabled','centered','offset')
grids = dict(grids)
start = monotonic()

@lru_cache(None)
def solver(cells):
    return jax.jit(build(cells))

def calc(tag,case,folder,wave,seedv=0.):
    cells,_,_,_,steps,nr=grids[tag]
    on=case!='disabled'
    b=float(case=='offset')
    run=tag+'_'+case
    params=np.array([scale,.026,.03,float(on),seedv])
    args=inputs('B',cells,end=516)
    step=.465/steps
    tab=np.repeat([[0.,wave.observe(wave.u)['Y2'],0.]],steps+1,axis=0)
    passes=[]
    for i in range(16):
        d,safe=map(np.asarray,solver(cells)(*args,b,tab,step,params))
        assert np.isfinite(d).all() and min(safe)>=-1.e-12 and safe[-1]>0
        eta=d[:,10]
        X=CubicSpline(eta,d[:,9])
        R=CubicSpline(eta,d[:,0])
        stop=np.searchsorted(d[:,23],gate)
        assert 4<stop<len(d)-4
        ix=slice(stop-4,stop+4)
        end=CubicSpline(d[ix,23],eta[ix])(gate).item()
        row=CubicSpline(eta,d)(end)
        assert row[31]==0 and (not on or max(d[stop-2:,9])<0)
        if on:
            kap=lambda t: R(t)**2*np.maximum(X(t),0.)**3
            u,ans=wave.advance(end,kap,lambda t:b*R(t),steps)
        else:
            u=wave.u
            ans=np.column_stack([tab,np.zeros(steps+1)])
        change=np.max(abs(tab-ans[:,:3]))
        passes.append(dict(run=run,iteration=i+1,change=change,eta=end,H=ans[-1,2],
                           D=row[26],work=max(abs(d[:,19]))))
        print(run,i+1,round(monotonic()-start,2),*[round(x,10) for x in
              (change,end,ans[-1,2],row[26],passes[-1]['work'])],flush=True)
        if not on or (change<1.e-8 and abs(end-step*steps)<1.e-10):
            break
        tab=ans[:,:3]
        step=end/steps
    else:
        raise RuntimeError('Feedback did not converge')
    r4=CubicSpline(d[:,0],d)(4.)
    status=dict(run=run,ground=wave.G,residual=wave.resid,eta=end,eta4=r4[10],s4=r4[23],
                R=row[0],k=row[1],m=row[3],rho=row[2],H=ans[-1,2],D=row[26],
                pbar=row[24],speed=row[25],initial=scale*seedv**4,norm=max(abs(ans[:,3])),
                flux=row[32],work=row[33],proper=row[2]*row[0]**3,
                Wtrace=row[13],Wr=row[14],peak=max(d[:,11]),Xmax=max(d[:,9]),
                Xlate=max(d[stop-2:,9]),lastGate=eta[np.nonzero(d[:,31])[0][-1]],
                etaMax=eta[-1],chiLeft=emitter.end-d[:,34].max(),Rmax=d[-1,0],
                **{fields[i]:max(abs(d[:,i])) for i in (6,7,8,18,19,27)})
    save(folder/(run+'_passes.csv'),passes)
    save(folder/(run+'_wall.csv'),[status])
    np.savez(folder/(run+'.npz'),u=u,V=wave.V,G=wave.G,d=d,tab=tab)
    return status

def system(tag):
    cells,N,L,dims,steps,nr=grids[tag]
    return (Shifted if tag=='shift' else Four)(10,N,L,dims).ground()

if __name__=='__main__':
    if not __debug__ or len(sys.argv)<3:
        raise SystemExit('python3 -B collect_wave.py CACHE GRID [GRID ...]')
    folder=Path(sys.argv[1])
    folder.mkdir(exist_ok=True,parents=True)
    for tag in sys.argv[2:]:
        wave=system(tag)
        for case in cases:
            calc(tag,case,folder,wave)
