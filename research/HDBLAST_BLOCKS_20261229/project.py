"""Project the released wavefunctions onto complete radial free occupations."""
import csv, sys
from pathlib import Path
from collections import defaultdict
import numpy as np

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parent/'HDBLAST_PROBE_20261229'))
from finite import overlaps
from emit import system,one
from switch import ramp
sys.path.insert(0,str(root))
from moments import moment_row

cut=60
tags=('three','adapt','large','full')


def project(wave,u):
    a=wave.basis(u,True).reshape(wave.N,*wave.dims)
    for n,m in enumerate(wave.dims,1):
        v=overlaps(m,cut//2,n,wave.rad[n-1][3])
        a=np.moveaxis(np.moveaxis(a,n,-1)@v.T,-1,n)
    return a


def rows(wave,u,key,stage):
    p=project(wave,u)
    weights=[]
    groups=defaultdict(dict)
    for s in range(cut//2+1):
        for i in range(s+1):
            for j in range(s+1-i):
                k=s-i-j
                v=p[:,i,j,k]
                weights.append(dict(run=key,stage=stage,t1=2*i,t2=2*j,t3=2*k,p=np.vdot(v,v).real))
                if s<=cut//2:
                    groups[2*s,2*(i+2*j+3*k)][2*i]=v
    cross=[]
    for (N,E),g in sorted(groups.items()):
        for i,v in g.items():
            for j,w in g.items():
                if i<j:
                    z=np.vdot(v,w)
                    cross.append(dict(run=key,stage=stage,N=N,E=E,left=i,right=j,re=z.real,im=z.imag))
    return weights,cross


def produce(source=None,grids=tags):
    w,c,d=[],[],[]
    for tag in grids:
        for b in (0,1):
            key=f'B10b{b}_{tag}'
            if source is None:
                wave,psi,_=one('B',10,b,tag)
            else:
                wave=system(tag,10)
            for stage in (['pulse','ground'] if b else ['pulse']):
                if source is None:
                    state,_=ramp(wave,psi if stage=='pulse' else wave.u,.15,75)
                else:
                    state=np.load(source/(key+('p' if stage=='pulse' else 'z')+'final.npy'))
                a,z=rows(wave,state,key,stage)
                d.append(moment_row(wave,state,key,stage))
                print(key,stage,len(a),len(z),'missing',1-sum(v['p'] for v in a),flush=True)
                w.extend(a)
                c.extend(z)
    return w,[r for r in c if r["N"]<=30],[r for r in c if r["N"]>30],d


def save(name,rows):
    with (root/name).open('w',newline='') as f:
        out=csv.DictWriter(f,rows[0],lineterminator='\n')
        out.writeheader()
        out.writerows(rows)


if __name__=='__main__':
    assert __debug__
    grids=[g for g in tags if g in sys.argv] or tags
    for name,rows in zip(('weights.csv','cross.csv','high.csv','moments.csv'),produce(grids=grids)):
        if '--write' in sys.argv:
            assert list(grids)==list(tags)
            save(name,rows)
        with (root/name).open() as f:
            old=[r for r in csv.DictReader(f) if r['run'].split('_')[1] in grids]
        for a,b in zip(rows,old,strict=True):
            for k,v in a.items():
                if k in ("X","Y","J","F","I"):
                    assert abs(v-float(b[k]))<2.e-7*max(1.,abs(v))
                elif k in ('p','re','im'):
                    assert abs(v-float(b[k]))<1.e-7
                else:
                    assert str(v)==b[k]
        print(name,len(rows),'matched')
