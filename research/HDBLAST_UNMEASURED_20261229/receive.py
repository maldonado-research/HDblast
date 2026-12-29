"""Fold detector amplitudes with coherent launch states and their dephased controls."""
import sys,csv
from pathlib import Path
from collections import defaultdict
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from kick_source import grids,tags,Tower,Rebased
from finite import overlaps
from backward import record


def project(wave,u,cut=40):
    a=wave.basis(u,True).reshape(wave.N,*wave.dims)
    assert abs(np.linalg.norm(a)-1)<1.e-10
    for n,m in enumerate(wave.dims,1):
        v=overlaps(m,cut//(2*n),n,wave.rad[n-1][3])
        a=np.moveaxis(np.moveaxis(a,n,-1)@v.T,-1,n)
    return a


def amplitudes():
    groups=defaultdict(list)
    for r in csv.DictReader((root/'amplitude.csv').open()):
        key=int(r['cut']),float(r['T']),float(r['area'])
        t=tuple(int(r[k]) for k in ('x','b','c'))
        groups[key].append((t,complex(float(r['re']),float(r['im']))))
    return groups


def free_moments(wave,u):
    a=wave.basis(u,True).reshape(wave.N,*wave.dims)
    pad=np.pad(a,((0,0),(0,1),(0,1),(0,1)))
    out=np.zeros_like(pad)
    for n,m in enumerate(wave.dims,1):
        f=wave.rad[n-1][3]
        j=np.arange(m+1)
        side=.5*(n/f-f/n)*np.sqrt((j[:-1]+1)*(j[:-1]+n*n/2))
        H=n*(np.diag((2*j+n*n/2)*(n/f+f/n)/2-n*n/2)+np.diag(side,1)+np.diag(side,-1))
        out+=np.moveaxis(np.moveaxis(pad,n,-1)@H,-1,n)
    return np.vdot(pad,out).real,np.vdot(out,out).real


def inputs(cache):
    stats=[]
    weights={(r['run'],r['stage'],tuple(int(r[k]) for k in ('t1','t2','t3'))):float(r['p'])
             for r in csv.DictReader((root.parent/'HDBLAST_BLOCKS_20261229'/'weights.csv').open())}
    for tag in tags:
        wave=(Tower if tag=='three' else Rebased)(10,*grids[tag])
        for b,stage in [(0,'pulse'),(1,'pulse'),(1,'ground')]:
            key=f'B10b{b}_{tag}'
            u=np.load(cache/(key+('p' if stage=='pulse' else 'z')+'final.npy'))
            e,l2=free_moments(wave,u)
            stats.append(dict(run=key,stage=stage,E=e,L2=l2))
            a=project(wave,u)
            v={(2*i,2*j,2*k):a[:,i,j,k] for i,j,k in np.ndindex(a.shape[1:]) if i+2*j+3*k<=20}
            for t,w in v.items():
                assert abs(np.vdot(w,w).real-weights[key,stage,t])<1.e-8
            yield key,stage,v
    record("free.csv",stats)


def compute(cache):
    groups=amplitudes()
    for run,stage,v in inputs(cache):
        for (cut,T,area),pairs in groups.items():
            by_e=np.zeros((cut//2+1,len(v[0,0,0])),complex)
            by_en=defaultdict(lambda:np.zeros(by_e.shape[1],complex))
            direct=np.zeros_like(by_e[0])
            for t,y in pairs:
                x,b,c=t
                e=x+2*b+3*c
                w=v[t]*y.conjugate()
                by_e[e//2]+=w
                by_en[e,sum(t)]+=w
                direct+=w*np.exp(-.111j*e)
            joint=sum(np.vdot(w,w).real for w in by_en.values())
            gram=by_e.conj()@by_e.T
            z=np.array([np.trace(gram,h) for h in range(len(gram))])
            assert abs(z[0].imag)<1.e-12
            assert abs(z[0].real+2*(z[1:]@np.exp(-.222j*np.arange(1,len(z)))).real
                       -np.vdot(direct,direct))<1.e-12
            for h,r in enumerate(z):
                yield dict(run=run,stage=stage,cut=cut,T=T,area=area,h=h,
                           re=r.real,im=r.imag,joint=joint if h==0 else 0)


if __name__=='__main__':
    if not __debug__ or len(sys.argv)<2:
        raise SystemExit('python3 -IB receive.py CACHE [--write]')
    record('harmonics.csv',list(compute(Path(sys.argv[1]))))
