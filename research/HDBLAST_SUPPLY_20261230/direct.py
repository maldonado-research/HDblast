"""Replay the accepted shell trajectory. Read local scalar gradients before projection.
Usage: python3 -B direct.py CACHE [METER_CACHE]
CACHE is from collect_wave.py. METER_CACHE is optional for old 35-column caches.
"""
import csv
import inspect
import sys
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
if not (here/'bulk.py').exists():
    here = here.parent/'study'
sys.path.insert(0, str(here))
import bulk
from collect_wave import cases, grids, scale


def observed():
    # Append observations only. Reuse the original right hand side and RK stages.
    src = inspect.getsource(bulk.build)
    anchor = '        safe = j.min('
    assert len(bulk.fields) == 39 and src.count(anchor) == 1
    more = '''        obs = j.concatenate([obs,j.array([kinetic,(normal*normal).sum(),grad,
                                             -(vwall*normal).sum()])])
'''
    env = vars(bulk).copy()
    exec(compile(src.replace(anchor,more+anchor),'<local stress>', 'exec'),env)
    return env['build']


def audit(name, data):
    a = data[(data[:,0]>=4.) & (data[:,0]<=4.75)]
    R,_,rho,_,rhoq = a[:,:5].T
    K,N,D,j = a[:,39:43].T
    E,P,t = (K+N+D)/2, (K+N-D)/2, (K-N)/2-D/6
    assert min(E)>0 and min(P)>0 and min(t)>0 and min(j)<0<max(j)
    excess = 1.5*(K-N-D)
    d = excess/(5*E)
    assert min(d)>.37 and max(d)<.43
    # Compare to a reconstruction from characteristics, bulk pressure and wall density.
    inc,ret = a[:,35:37].T
    pr = a[:,29]
    er = (inc+ret)/2-pr
    gr = er-pr
    kr = (rho-rhoq-bulk.xi*a[:,26]/R**4)/bulk.Z - gr - bulk.mu**2*bulk.cut**2*(a[:,9]+1)
    tr = kr-(inc+ret)/4-gr/6
    dr = (-er+pr+3*tr)/(5*er)
    error = max(np.max(abs(z)/E) for z in (E-er,P-pr,t-tr,K-kr,D-gr,j-a[:,28],j-(inc-ret)/4))
    derr = max(abs(d-dr))
    assert error < 1e-11 and derr < 1e-11
    # A null distribution saturating the trace lower bound, with the original flux.
    # Each sign distributes its energy equally over six signed tangent axes.
    e,p,q = E*(1+d),P-E*d,t-E*d
    assert min(p)>0 and min(q)>0
    c = np.sqrt(p/e)
    plus,minus = (e+j/c)/2,(e-j/c)/2
    assert min(plus)>0 and min(minus)>0 and max(c)<1
    assert max(np.max(abs(z)/E) for z in
               (plus+minus-e,c*(plus-minus)-j,c*c*(plus+minus)-p,
                (1-c*c)*(plus+minus)/3-q))<1e-12
    print(name,len(R),'d',min(d),max(d),'j/E',min(j/E),max(j/E),
          'slack',min((e*p-j*j)/E**2),'normalized error',error,'d error',derr,flush=True)
    return len(R),min(d),max(d),error,derr


def main():
    if not __debug__ or len(sys.argv) not in (2,3):
        raise SystemExit('python3 -B direct.py CACHE [METER_CACHE]')
    folder = Path(sys.argv[1])
    build = observed()
    audit_rows = []
    for tag in ('pilot','mesh'):
        cells,_,_,_,steps,_ = grids[tag]
        solve = bulk.jax.jit(build(cells))
        for case in cases:
            name = tag+'_'+case
            with np.load(folder/(name+'.npz')) as f:
                raw,tab = f['d'],f['tab']
            with (folder/(name+'_passes.csv')).open() as f:
                passes = list(csv.DictReader(f))
            # The accepted trajectory used the preceding iteration's time grid.
            eta = .465 if len(passes)==1 else float(passes[-2]['eta'])
            params = np.array([scale,.026,.03,float(case!='disabled'),0.])
            data,safe = map(np.asarray,solve(*bulk.inputs('B',cells,end=516),
                                             float(case=='offset'),tab,eta/steps,params))
            assert min(safe)>=-1e-12 and safe[-1]>0 and np.isfinite(data).all()
            assert np.max(abs(data[:,:raw.shape[1]]-raw)) < 1e-8
            if len(sys.argv)==3:
                with np.load(Path(sys.argv[2])/(name+'.npz')) as f:
                    assert np.max(abs(data[:,:39]-f['d'])) < 1e-8
            audit_rows.append(audit(name,data))
    n,lo,hi,err,derr = zip(*audit_rows)
    print('Total samples',sum(n),'range',min(lo),max(hi),'error',max(err),'d error',max(derr))


if __name__=='__main__':
    main()
