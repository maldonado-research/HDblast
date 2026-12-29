"""Full shell replay with backreaction. Run with --write only to regenerate."""
import csv
from pathlib import Path
import sys
import jax
import numpy as np
from engine import fields, build, inputs, cut

ROOT = Path(__file__).resolve().parent
# fixed clock slice chosen above the last activation on the trial mesh
R0 = 3.05
grids = [('base',320,256,1), ('low',320,128,1), ('high',320,512,1),
         ('fine',640,256,1)]
cols = len(fields)


def interpolate(rows, R):
    k = np.searchsorted(rows[:,0], R)
    assert 4 <= k <= len(rows)-4
    group = rows[k-4:k+4]
    r = group[:,0]
    # Eight-point local Lagrange formula in R
    t = np.array([np.prod(np.delete(R-r,i)/np.delete(a-r,i)) for i,a in enumerate(r)])
    return t @ group


def run():
    init, modes, costs, history = [], [], [], []
    for tag, cells, M, refine in grids:
        solver = jax.jit(build(cells,M))
        for src in ['B','A']:
            args = inputs(src,cells,M,refine)
            cases = [(1.,g,0.) for g in (1.,3.,6.,10.)]
            if tag == 'base':
                cases.extend([(1.,0.,0.),(0.,10.,0.)])
            if tag in ('base','fine'):
                cases.extend([(1.,g,2.5) for g in (0.,1.,3.,6.,10.)])
            for b,g,T in cases:
                label = f'{src}{int(g)}_{tag}' if b else src+'_off'
                if T:
                    label += '_fixed'
                y,safe = map(np.asarray,solver(*args,cut,b,g,T))
                assert np.all(np.isfinite(y)) and min(safe) > -1e-13 and safe[-1]>0
                i = np.searchsorted(y[:,0],4.)
                use = y[:i+1]
                on = use[:,9]>0
                j = int(np.flatnonzero(on)[-1])+1
                if b and not T:
                    assert use[j,0] < R0 and max(use[use[:,0]>=R0,9]) < 0
                a,e = [interpolate(y,R) for R in (R0,4.)]
                head = dict(run=label,src=src,r=1,b=int(b),g=int(g),M=M,cells=cells,refine=refine)
                if b*g and not T:
                    init.append(dict(**head,R=R0,eta=e[16]-a[16],x=a[14],p=a[15],
                                     E=a[10],H=a[17],end_x=e[14],end_p=e[15],end_E=e[10]))
                    for n,(re,im) in enumerate(a[cols:].reshape(2,M).T,1):
                        modes.append(dict(run=label,n=n,re=re,im=im))
                costs.append(dict(**head,fixed=T,inward=e[27],outward=e[28],pdv=e[29],
                                  net_trace=e[27]-e[28],peak=max(use[:,17]),off=use[j,0],eta4=e[16],k4=e[1],rho4=e[2],m4=e[3],
                                  Wtrace=e[23],Wr=e[24],H=e[17],E=e[10],
                                  forward=e[25],back=e[26],postback=e[26]-a[26],
                                  **{fields[q]:max(abs(use[:,q])) for q in (6,7,8,21,22,30)}))
                if tag=='base':
                    for R in np.linspace(2.02,4.,199):
                        row=interpolate(y,R)
                        history.append(dict(run=label,R=round(R,2),**{
                            fields[q]:row[q] for q in (1,9,10,14,15,16,17,18,20,23,24,25,26,27,28,29)}))
                print(label, 'off,H,E,gain,return',use[j,0],e[17],e[10],e[25],e[26],flush=True)
    return init,modes,costs,history


if __name__=='__main__':
    for name,rows in zip(['start','modes','runs','tracks'], run()):
        path = ROOT/(name+'.csv')
        if '--write' in sys.argv:
            with path.open('w',newline='') as f:
                w=csv.DictWriter(f,rows[0],lineterminator='\n')
                w.writeheader()
                w.writerows(rows)
        else:
            with path.open() as f:
                old=list(csv.DictReader(f))
            for x,y in zip(rows,old,strict=True):
                assert x.keys()==y.keys()
                for k,v in x.items():
                    if isinstance(v,str):
                        assert y[k]==v
                    else:
                        np.testing.assert_allclose(v,float(y[k]),rtol=1e-6,atol=2e-9)
        print(name,len(rows))
