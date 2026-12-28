"""Run a compact reproduction or rebuild all published tables with --full --write."""
from pathlib import Path
import sys
import csv
from collections import namedtuple
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import surface, uniform, uniform_coupled
from spectrum import potential,evolve
from tail import tail_bound,thermal_pair

if not __debug__:
    raise SystemExit('Enable assertions')

Case=namedtuple('Case','label method source cells modes weight mu degree g cutoff refine')
sources={'A':(0,3.16e-9),'B':(200,1.e-12)}
variants={'weak':(1,.0055,8,1),'lower':(.5,.0055,8,100),
          'higher':(2,.0055,8,100),'threshold':(1,.0065,8,100),'zero':(1,.0055,0,100)}


def plan():
    for src in sources:
        for n in (160,320,640):
            for mu in ([8] if n==640 else [8,0]):
                for method in ['inverse']+(['uniform'] if n<640 else [])+(['high'] if n==320 else []):
                    yield Case('classical',method,src,n,0,0,mu,5,1,.0055,1)
        for n,l in [(160,128),(320,64),(320,128),(320,256),(320,512),(640,256)]:
            for w in ([10,100,1000] if (n,l) in ((160,128),(320,256)) else [100]):
                yield Case('coupled','inverse',src,n,l,w,8,5,1,.0055,1)
        yield Case('angular','inverse',src,320,128,100,8,4,1,.0055,1)
        yield Case('coupled','high',src,320,128,100,8,5,1,.0055,1)
        for label,(g,cut,mu,w) in variants.items():
            yield Case(label,'inverse',src,320,256,w,mu,5,g,cut,1)
    yield Case('refined','inverse','B',320,256,100,8,5,1,.0055,2)


def decode(h):
    fields={0:'u',4:'R',5:'rho',9:'mass_error',14:'tau',15:'phase',16:'p',17:'in_energy',
            18:'back_energy',19:'work',20:'energy_error',21:'charge_error',22:'q',23:'k_error',
            24:'k',26:'trace_error',38:'F',39:'E',41:'rhoq',42:'pq',43:'transfer',45:'pump',
            46:'returned_pump',47:'qwork',48:'qbalance'}
    fields.update(enumerate(['a','b','c','d','va','vb','vc','vd'],27))
    return {name:h[:,i] for i,name in fields.items() if i<h.shape[1]}


def solve(c):
    out={}
    if c.method=='inverse':
        z=surface.run(c.cells,*sources[c.source],mu=c.mu,degree=c.degree,
                      refine=c.refine,modes=c.modes,xi=c.weight*1.e-6,output=out,
                      threshold=c.cutoff,coupling=c.g)
    elif c.modes:
        z=decode(uniform_coupled.run(c.cells,*sources[c.source],output=out))
    else:
        z=decode(uniform.run(c.cells,*sources[c.source],mu=c.mu,high=c.method=='high'))
    return z,out.get('spectrum')


def statistics(occ):
    n=np.arange(1,len(occ)+1,dtype=float)
    energy=n**3@occ
    def planck(b):
        u=np.exp(-b*n)
        return u/(1-u)
    b=brentq(lambda v:n**3@planck(v)-energy,.001,10.)
    expected=planck(b)
    gap,mode=thermal_pair(occ)
    return dict(count=n**2@occ,energy=energy,inv_temp=b,planck_count=n**2@expected,
                pair_gap=gap,pair_index=mode,peak=int(1+np.argmax(n**3*occ)),
                relative_sd=np.sqrt(2*n**4@(occ*(1+occ)))/energy,
                vacuum_probability=np.exp(-.5*(n**2@np.log1p(occ)))),expected


def is_primary(c):
    return c.label=='coupled' and c.cells==320 and c.weight==100 and c.modes==512


def tables(loader,full=True):
    rows,checks,profiles,spectra=[],[],[],[]
    for c in plan():
        if not full and not (c.source=='B' and c.cells==160 and c.mu==8 and
            c.method=='inverse' and c.weight in (0,100)):
            continue
        print(*c,flush=True)
        z,occ=loader(c)
        R=z['R']
        assert min(np.diff(R))>0 and R[-1]>4 and abs(z['u'][-1]-.42)<1.e-11
        row=dict(c._asdict())
        for key in ('R','rho','p','in_energy','back_energy','work','k','q'):
            row[key]=z[key][-1]
        for key in ('mass_error','energy_error','k_error','charge_error','trace_error'):
            row[key]=max(abs(z[key]))
        for key in ('rho','p','k'):
            row[key+'375'],row[key+'4']=CubicSpline(R,z[key])([3.75,4])
        if c.modes:
            for key in ('F','rhoq','pq','pump','returned_pump','qwork'):
                row[key]=z[key][-1]
            row['balance']=max(abs(z['qbalance']))
            row['last_active']=max(R[z['F']>0])
            row['instant_energy']=z['E'][-1]
            row['peak_F']=max(z['F'])
            row['peak_fraction']=max(z['rhoq']/np.maximum(z['rho'],1.e-35))
            row['rhoq375'],row['rhoq4']=CubicSpline(R,z['rhoq'])([3.75,4])
            if row['F']==0.:
                stats,expected=statistics(occ)
                row.update(stats)
                assert np.isclose(row['energy'],z['E'][-1],rtol=1.e-11)
        rows.append(row)
        # Compare the fixed-history transfer evolution with both formulations.
        if (c.label=='classical' and c.mu==8 and c.method=='inverse' and c.cells in (160,320)
            or is_primary(c) or c.method=='high' and c.modes):
            V=potential(z)
            fixed=evolve(V,512)
            fine=evolve(V,512,2)
            n=np.arange(1,513)
            data=dict(c._asdict())
            stats,thermal=statistics(fine)
            data.update(stats)
            data.update(energy_tail=tail_bound(V,512),step_error=n**3@abs(fixed-fine))
            if c.modes:
                data.update(replay_error=n[:c.modes]**3@abs(fine[:c.modes]-occ))
            checks.append(data)
            if is_primary(c) or c.method=='inverse' and c.cells==320:
                for i,o,b in zip(n,occ if c.modes else fine,expected if c.modes else thermal):
                    spectra.append(dict(source=c.source,label=c.label,n=i,occupation=o,planck=b))
        if is_primary(c):
            grid=np.linspace(2,4,401)
            keys=['rho','p','rhoq','pq','F','E','transfer','k','pump','returned_pump']
            # Sample the nearest integrated states to avoid spline overshoot at onset.
            for j in np.unique(np.abs(R[:,None]-grid).argmin(axis=0)):
                profiles.append(dict(source=c.source,R=R[j],**{key:z[key][j] for key in keys}))
    return dict(results=rows,replay=checks,histories=profiles,spectra=spectra)


def compare(data,write=False):
    for name,rows in data.items():
        if not rows:
            continue
        file=root/(name+'.csv')
        if write:
            with file.open('w',newline='') as f:
                fields=list(dict.fromkeys(key for row in rows for key in row))
                w=csv.DictWriter(f,fields,lineterminator='\n')
                w.writeheader()
                w.writerows(rows)
        with file.open() as f:
            reference=list(csv.DictReader(f))
        if len(rows)!=len(reference):
            assert len(rows) in (1,2)
            reference=[v for v in reference if v['source']=='B' and v['cells']=='160' and
                       v['mu']=='8' and v['method']=='inverse' and v['weight'] in ('0','100')]
        for a,b in zip(rows,reference,strict=True):
            assert a.keys()=={k for k,v in b.items() if v!=''}
            for k,v in a.items():
                if isinstance(v,str):
                    assert b[k]==v
                else:
                    assert np.isclose(v,float(b[k]),atol=1.e-8,rtol=5.e-6),(k,v,b[k])
        print('Matched',len(rows),name)


if __name__=='__main__':
    full='--full' in sys.argv
    write='--write' in sys.argv
    assert full or not write
    compare(tables(solve,full),write)
