"""Compare receiver laws. Use --full for all rows, add --write to regenerate CSVs."""
from pathlib import Path
import sys
import csv
import numpy as np
from scipy.interpolate import CubicSpline

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import delay
import uniform_delay
from traces import Target, training, shape

if not __debug__:
    raise SystemExit("Enable assertions")
sources = [(0,.00175,3.16e-9),(200,.05,1.e-12)]
target = Target()
laws = {
    'direct': (0,0,0,None), 'phase': (15,0,0,None),
    'half': (0,.5,8,None), 'mixed': (15,1,8,.16),
    'slow': (0,1,32,target), 'simple': (0,1,8,.64),
    'leak': (0,.99,8,.64), 'high': (0,1,8,1.),
    'fit': (0,1,64,target), 'both': (15,1,64,target)}
grid = np.linspace(3.,4.,101)


def plan(full):
    if not full:
        return [('inverse',160,key) for key in ('direct','fit')]
    return ([('inverse',n,key) for n in (160,320,640) for key in laws
             if (n==320 or n==160 and key!='both' or key in ('direct','phase','simple','fit'))]
            + [('uniform',320,key) for key in laws if key not in ('direct','both')])


def solve(method,n,key,i):
    g,f,h,cap=laws[key]
    if method=='inverse':
        return delay.run(n,*sources[i],g,f,h,cap=cap)
    return uniform_delay.run(n,*sources[i],g,f,h,cap=cap)


def analyze(method,n,key,i,raw):
    if method=='uniform':
        cols={4:'R',5:'rho',6:'bilinear',9:'mass_error',14:'tau',15:'X_energy',
              16:'reserve',17:'in_energy',18:'back_energy',19:'work',20:'energy_error',
              21:'charge_error',23:'k_error',24:'k'}
        z={name:raw[:,j] for j,name in cols.items()}
    else:
        z=raw
        if key=='direct' and n==320 and i==1:
            np.testing.assert_allclose(training(z),np.loadtxt(here/'target.csv',delimiter=',',skiprows=1),
                                       rtol=1.e-8,atol=1.e-11)
    r=z['R']
    assert min(np.diff(r))>0 and r[0]==2 and r[-1]>4.1
    for field in ('rho','reserve','X_energy','k'):
        assert min(z[field])>=-1.e-13
    def at(field):
        return CubicSpline(r,z[field],extrapolate=False)(grid)
    rho,k=at('rho'),at('k')
    result=dict(method=method,cells=n,law=key,source='AB'[i])
    for field in ('tau','k','rho','X_energy','reserve','in_energy','back_energy','work'):
        result[field]=at(field)[-1]
    result['balance']=result['in_energy']-result['back_energy']-result['work']-64*rho[-1]-result['X_energy']-result['reserve']
    for field in ('mass_error','charge_error','energy_error','k_error','bilinear','source_energy_error','source_mass_error'):
        result[field]=max(abs(z[field])) if field in z else ''
    _,_,rate,cap=laws[key]
    lo=hi=required=fit_error=''
    if cap is not None:
        power=z['k']*np.array([cap(v) if callable(cap) else cap*shape(v) for v in r])
        gaps=np.flatnonzero(power>rate*z['reserve'])
        if len(gaps):
            j=gaps[0]
            assert j>0
            lo,hi=r[j-1],r[j]
        if not len(gaps) or lo>=4.:
            m=(r>2)&(r<=4.)
            assert min(z['reserve'][m])>0
            required=max(power[m]/z['reserve'][m])
        if callable(cap):
            fit_error=max(abs(100*(grid**4*rho/[cap.primitive(v) for v in grid]-1)))
    result.update(last_before_loss=lo,first_loss=hi,sampled_rate=required,max_target_miss_percent=fit_error)
    return result,rho,k


def tables(loader,full):
    summaries,balances,profiles=[],[],[]
    for method,n,key in plan(full):
        print(method,n,key,flush=True)
        (a,r,k),(b,s,l)=[analyze(method,n,key,i,loader(method,n,key,i)) for i in range(2)]
        balances.extend([a,b])
        d=100*((r/r[0])/(s/s[0])-1)
        dk=100*(k/l-1)
        summaries.append(dict(method=method,cells=n,law=key,D325=d[25],D350=d[50],D375=d[75],
            D400=d[100],maxabsD=max(abs(d)),maxabsDensity=max(abs(100*(r/s-1))),dk375=dk[75]))
        if method=='inverse' and n==320:
            profiles.extend(dict(law=key,R=x,rhoA=y,rhoB=z,kA=j,kB=m,D=v,dk=w)
                            for x,y,z,j,m,v,w in zip(grid,r,s,k,l,d,dk))
    return {'summary':summaries,'balances':balances,'profiles':profiles}


def output(data,write,full=True):
    for name,rows in data.items():
        path=here/(name+'.csv')
        if write:
            with path.open('w',newline='') as stream:
                writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)
        with path.open() as stream:
            ref=list(csv.DictReader(stream))
        if not full:
            if name=='profiles':
                assert not rows
                continue
            ref=[o for o in ref if o['method']=='inverse' and o['cells']=='160'
                 and o['law'] in ('direct','fit')]
        for row,old in zip(rows,ref,strict=True):
            assert row.keys()==old.keys()
            for k,v in row.items():
                if isinstance(v,str):
                    assert v==old[k]
                else:
                    assert np.isclose(v,float(old[k]),atol=2e-7 if k in ('sampled_rate','max_target_miss_percent',
                       'maxabsDensity','maxabsD','D325','D350','D375','D400','D','dk','dk375') else 3e-9,rtol=2e-7),(k,v,old[k])
        print(name,len(rows),'passed')


if __name__=='__main__':
    full='--full' in sys.argv
    write='--write' in sys.argv
    assert full or not write
    output(tables(solve,full),write,full)
