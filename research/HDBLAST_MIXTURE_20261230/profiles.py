"""Replay SUPPLY and retain one-sided bulk gradients, without changing RK stages.

python3 -B profiles.py HDBLAST_SUPPLY_20261230 CACHE OUT [--grid pilot mesh]
CACHE contains the *_passes.csv and *.npz from collect_wave.py.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import numpy as np

GRIDS={'pilot':320,'mesh':640}
CASES=('disabled','centered','offset')
LAYERS=13


def instrument(source, refine=False):
    raw=source.read_bytes()
    sha='37d24308e7c8e498f5cb9ab2379f43124703f0488521b7bab2b02495f98269a3'
    if hashlib.sha256(raw).hexdigest()!=sha:
        raise ValueError('Expected the archived SUPPLY bulk.py')
    code=raw.decode('utf-8')
    if refine:
        assert code.count('cells in (160,320,640)')==1
        code=code.replace('cells in (160,320,640)','cells in (160,320,640,1280)')
    stop='return dz,obs,safe'
    assert code.count(stop)==1
    # q[:,:,-1] contains the final matter boundary closure here. "edge"
    # is the distinct one-sided extrapolation used by the metric quadrature.
    code=code.replace(stop,'''obs = j.concatenate([obs,j.array([s,C]),trace.ravel(),vwall.ravel(),normal.ravel(),
                             edge.ravel(),r[-layers:],a[-layers:],field[:,:,-layers:].ravel(),
                             q[:,:,-layers:].ravel(),char[:,:,-layers:].ravel()])
        return dz,obs,safe''')
    mod={'__file__':str(source),'layers':LAYERS}
    exec(compile(code,str(source),'exec'),mod)
    return mod


def record(mod,solve,cache,out,grid,case):
    cells=GRIDS[grid]
    name=grid+'_'+case
    with np.load(cache/(name+'.npz')) as z:
        d,tab=z['d'],z['tab']
    with (cache/(name+'_passes.csv')).open() as f:
        passes=list(csv.DictReader(f))
    assert d.shape==(516*(cells//40)+1,39) and tab.shape==(121,3)
    assert all(row['run']==name for row in passes)
    # collect_wave.py saves the INPUT moment table for the last iteration.
    step=(.465 if len(passes)==1 else float(passes[-2]['eta']))/(len(tab)-1)
    params=np.array([5.,.026,.03,float(case!='disabled'),0.])
    args=mod['inputs']('B',cells,end=516)
    data,safe=map(np.asarray,solve(*args,float(case=='offset'),tab,step,params))
    assert min(safe)>=-1.e-12 and safe[-1]>0 and np.isfinite(data).all()
    diff=abs(data[:,:39]-d).max()
    assert diff<1.e-9
    region=(d[:,0]>3.96)&(d[:,0]<4.8)
    data=data[region]
    trace,v,n,edge=data[:,41:57].reshape(len(data),4,4).transpose(1,0,2)
    # Sort the radial arrays from the receiver toward the emitter.
    radial=data[:,57:].reshape(len(data),14,LAYERS)[:,:,::-1]
    r,a=radial[:,0],radial[:,1]
    phi,q,char=radial[:,2:].reshape(len(data),3,4,LAYERS).transpose(1,0,2,3)
    assert np.max(abs(r[:,0]-data[:,0]))<1.e-13
    assert np.max(abs(char[:,:,0]/data[:,40,None]-v+n))<1.e-13
    np.savez(out/(name+'_fields.npz'),cells=cells,d=data[:,:39],emitter=data[:,39],C=data[:,40],
             trace=trace,v=v,n=n,edge=edge,r=r,a=a,phi=phi,q=q,char=char)
    print(name,'maximum change to the 39 cached observables',diff,'buffered rows',len(data),flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Keep assertions enabled.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('supply',type=Path)
    ap.add_argument('cache',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--grid',nargs='+',choices=GRIDS,default=list(GRIDS))
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    mod=instrument(args.supply.resolve()/'bulk.py')
    for grid in args.grid:
        solve=mod['jax'].jit(mod['build'](GRIDS[grid]))
        for case in CASES:
            record(mod,solve,args.cache,args.out,grid,case)
