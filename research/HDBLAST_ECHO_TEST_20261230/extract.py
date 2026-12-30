"""Record near-receiver profiles during a final SUPPLY bulk pass.

Use the original HDBLAST_SUPPLY_20261230 directory and its sibling studies.
The cache is the directory produced by collect_wave.py, not the summary CSVs.
This requires the same Python, NumPy, SciPy and JAX environment as SUPPLY.
"""
import argparse
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np


def instrument(source):
    """Add diagnostics only. Keep the time integrator and all RHS equations intact."""
    raw = source.read_bytes()
    expected = '37d24308e7c8e498f5cb9ab2379f43124703f0488521b7bab2b02495f98269a3'
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError('Expected the archived HDBLAST_SUPPLY_20261230/bulk.py')
    code = raw.decode('utf-8')
    needle = 'return dz,obs,safe'
    assert code.count(needle)==1
    # q² and angular are the quantities used by the metric integrator. At
    # the outermost point q² uses the extrapolated characteristic data,
    # distinct from the boundary closure used later by the matter evolution.
    code = code.replace(needle, '''profile = j.stack([r,a,H,m,qq,angular,Hr])[:,-49:]
        return dz,j.concatenate([obs, j.array([s,C]), profile.ravel()]),safe''')
    mod = {'__file__':str(source)}
    exec(compile(code,str(source),'exec'),mod)
    return mod


def replay(mod,tag,cache,out,case='centered'):
    cells = {'pilot':320,'mesh':640}[tag]
    run = tag+'_'+case
    with np.load(cache/(run+'.npz')) as z:
        d,tab = z['d'],z['tab']
    with (cache/(run+'_passes.csv')).open() as f:
        passes = list(csv.DictReader(f))
    # collect_wave saves the INPUT moment table on the last iteration.
    # Its step uses the previous trigger time, or the initial guess on pass 1.
    assert d.shape==(516*(cells//40)+1,39) and tab.shape==(121,3)
    assert all(row['run']==run for row in passes)
    step = (.465 if len(passes)==1 else float(passes[-2]['eta']))/(len(tab)-1)
    params = np.array([5.,.026,.03,float(case!='disabled'),0.])
    args = mod['inputs']('B',cells,end=516)
    simulate = mod['jax'].jit(mod['build'](cells))
    data,safe = map(np.asarray,simulate(*args,float(case=='offset'),tab,step,params))
    assert min(safe)>=-1.e-12 and safe[-1]>0 and np.isfinite(data).all()
    diff = abs(data[:,:39]-d).max()
    print(run,'all cached diagnostics max discrepancy',diff,'safety',safe,flush=True)
    assert diff < 1.e-9

    # For source B the emitter-clock step is constant. Keep a buffer in
    # wall radius for interpolation and for both legs of finite echoes.
    u = np.arange(len(d))*(.001/(cells//40))
    choose = (d[:,0]>3.89)&(d[:,0]<5.18)
    data = data[choose]
    r,a,H,m,qq,angular,Hr = data[:,41:].reshape(len(data),7,-1).transpose(1,0,2)
    assert np.max(abs(r[:,-1]-data[:,0]))<1.e-13
    assert np.max(abs(m[:,-1]-data[:,3]))<1.e-13
    print('samples',len(data),'minimum radial coverage',np.min(r[:,-1]-r[:,0]),
          'wall radial step range',np.min(r[:,-1]-r[:,-2]),np.max(r[:,-1]-r[:,-2]))
    np.savez(out/(run+'_gap.npz'),cells=cells,u=u[choose],d=data[:,:39],s=data[:,39],C=data[:,40],
             r=r,a=a,H=H,m=m,qq=qq,angular=angular,Hr=Hr)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('supply',type=Path,help='HDBLAST_SUPPLY_20261230 directory')
    ap.add_argument('cache',type=Path,help='collect_wave.py output directory')
    ap.add_argument('out',type=Path,help='destination for *_gap.npz')
    ap.add_argument('--grid',nargs='+',choices=['pilot','mesh'],default=['pilot','mesh'])
    ap.add_argument('--case',nargs='+',choices=['disabled','centered','offset'],default=['centered'])
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    mod=instrument(args.supply.resolve()/'bulk.py')
    for tag in args.grid:
        for case in args.case:
            replay(mod,tag,args.cache,args.out,case)
