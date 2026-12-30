"""Launch four multiplets from the joint ground. Invoke with a writable cache and grid."""
import csv
from pathlib import Path
import sys
from time import monotonic
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
here=Path(__file__).resolve().parent
probe=here.parent/'HDBLAST_PROBE_20261229'
sys.path.insert(0,str(probe))
from tower import Rebased, radial, pi
from emit import solver,fields,inputs,save
from switch import release

grids={
    'pilot':(320,63,4.5,(8,6,6,6),120,40),
    'time':(320,63,4.5,(8,6,6,6),240,80),
    'mesh':(640,63,4.5,(8,6,6,6),120,40),
    'shift':(320,79,5.,(10,7,8,8),144,48),
    'middle':(320,79,5.,(10,7,8,8),144,48),
    'wide':(320,95,5.25,(12,9,9,10),192,64),
}

class Four(Rebased):
    def mix(self,u,mat):
        x=u.reshape(self.N,*self.dims)
        w,a,b,c=self.dims
        v=mat[2]@x@mat[3]
        v=mat[1]@v.reshape(-1,a,b*c)
        return (mat[0]@v.reshape(-1,w,a*b*c)).reshape(self.shape)


class Shifted(Four):
    def __init__(self,g,N,L,dims):
        self.g=g
        self.N=N
        self.dims=dims
        self.M=len(dims)
        self.L=L
        self.y=(np.arange(1,N+1)*2/(N+1)-1)*L
        self.t=(pi*np.arange(1,N+1)/(2*L))**2/2
        self.s=self.y**2
        self.pot0=(self.s-1)/2
        self.V=np.zeros(N)
        self.h=0.
        self.rad=[]
        # Wavefunction in pump Y and radial position quadrature.
        for n,m in enumerate(dims,1):
            f=np.sqrt(n*np.sqrt(n*n+2.25*g*g))
            u,v,e=radial(n,m,f)
            self.rad.append((u,v,e,f))
            w2=n*n+g*g*self.s
            self.V=np.asarray(self.V).reshape(-1,1)+np.zeros(m)
            self.V=self.V.reshape(N,-1,m)+(.5*(w2[:,None]-f*f)*u-.5*n*n*np.sqrt(w2[:,None]))[:,None,:]
            self.V=self.V.reshape(N,-1)
            self.h=(np.asarray(self.h).reshape(-1,1)+e).ravel()
        self.shape=(N,len(self.h))
        self.size=N*len(self.h)
        self.D=self.t[:,None]+self.h
        self.V=self.V+self.pot0[:,None]


def feedback(wave,tag,b):
    cells,_,_,_,steps,_=grids[tag]
    args=inputs('B',cells)
    step=.462/steps
    tab=np.repeat([[0.,wave.observe(wave.u)['Y2'],0.]],steps+1,axis=0)
    passes=[]
    for i in range(12):
        data,safe=map(np.asarray,solver(cells)(*args,float(b),tab,step))
        assert np.isfinite(data).all() and min(safe)>=-1.e-12 and safe[-1]>0
        eta=data[:,10]
        X=CubicSpline(eta,data[:,9])
        R=CubicSpline(eta,data[:,0])
        end=CubicSpline(data[:,0],eta)(4.).item()
        assert max(X(eta[eta>=end]))<0
        kap=lambda t: R(t)**2*np.maximum(X(t),0.)**3
        u,ans=wave.advance(end,kap,lambda t:b*R(t),steps)
        change=np.max(abs(tab-ans[:,:3]))
        passes.append(dict(run=tag+str(b),iteration=i+1,change=change,eta=end,H=ans[-1,2],work=max(abs(data[:,19]))))
        print(tag,b,i+1,round(monotonic()-start,2),change,end,ans[-1,2],passes[-1]['work'],flush=True)
        if change<1.e-8 and abs(end-step*steps)<1.e-10:
            break
        tab=ans[:,:3]
        step=end/steps
    else:
        raise RuntimeError('Failed feedback iteration')
    row=CubicSpline(data[:,0],data)(4.)
    j=np.searchsorted(data[:,0],4.)
    status=dict(run=tag+str(b),b=b,eta=end,norm=max(abs(ans[:,3])),
                k4=row[1],rho4=row[2],m4=row[3],Wtrace=row[13],Wr=row[14],
                inward=row[15],outward=row[16],pdv=row[17],peak=max(data[:j,11]),
                **{fields[i]:max(abs(data[:j+1,i])) for i in (6,7,8,18,19)})
    return u,passes,status


def produce(folder,tag):
    global start
    start=monotonic()
    folder.mkdir(parents=True,exist_ok=True)
    cells,N,L,dims,steps,nr=grids[tag]
    wave=(Shifted if tag=='shift' else Four)(10,N,L,dims).ground()
    print('Ground',tag,wave.G,wave.resid,monotonic()-start,flush=True)
    summary=[]
    def export(name,u):
        v=wave.observe(u)
        r,mt,z=release(wave,u,name,'initial',150,nr/.15)
        a=wave.basis(z,True).reshape(N,*dims)
        np.save(folder/(name+'.npy'),a)
        vals=dict(run=name,ground=wave.G,residual=wave.resid,chi4=v['chi'],pump4=v['K'],
                  **{k:r[k] for k in ('H','K','free','W','defect','purity','top')},
                  f1=wave.rad[0][3],f2=wave.rad[1][3],f3=wave.rad[2][3],f4=wave.rad[3][3])
        for m in mt:
            n=m['n']
            vals['E'+str(n)]=n*n*(m['P']+n*n*m['Q']-n)/2
            vals['tail'+str(n)]=np.linalg.norm(a.take(-1,axis=n))**2
        print(name,vals['H'],vals['W'],vals['free'],vals['E4'],vals['defect'],monotonic()-start)
        summary.append(vals)
        save(folder/(tag+'_states.csv'),summary)

    export(tag+'_control',wave.u)
    for b in (0,1):
        u,passes,status=feedback(wave,tag,b)
        save(folder/(tag+str(b)+'_passes.csv'),passes)
        save(folder/(tag+str(b)+'_wall.csv'),[status])
        export(tag+('_offset' if b else '_centered'),u)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<3:
        raise SystemExit('python3 -B launch.py CACHE GRID [GRID ...]')
    for tag in sys.argv[2:]:
        produce(Path(sys.argv[1]),tag)
