"""Freeze a two-outcome energy-preserving measurement and test it on other grids."""
import sys,csv
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from decision import coeff,load,logF,settings,ref,root

def test(train,probe):
    a,b=train
    x,y=probe
    p,q=coeff(a,a).real,coeff(b,b).real
    g=coeff(a,b)
    d=p*q-abs(g)**2
    scale=np.sqrt(np.maximum(0,(p-q)**2+4*d))
    valid=(p+q>1.e-14)&(d>1.e-8*(p+q)**2)
    valid[0]=False
    # Sign of the unnormalized projector difference on its support.
    def mean(z):
        u,v=coeff(a,z),coeff(b,z)
        i=valid
        proj=(q[i]*abs(u[i])**2+p[i]*abs(v[i])**2-2*(u[i].conj()*g[i]*v[i]).real)/d[i]
        assert min(proj)>-2.e-12 and sum(proj)<1+1.e-9
        support=(2*(abs(u[i])**2-abs(v[i])**2)-(p[i]-q[i])*proj)/scale[i]
        diagonal=np.sign(p[~i]-q[~i])*coeff(z,z).real[~i]
        return support.sum()+diagonal.sum()
    return .5+.25*(mean(x)-mean(y)),valid.sum()

def build(path):
    table={k:load(path/f'phases_{k}.csv') for k in settings}
    for label in ['lower','middle','upper','nominal']:
        for size in [2,4,8,16,32,64,128,256]:
            def pair(k):
                return [table[k][s,label][:size] for s in 'AB']
            train=pair(ref)
            for key in settings:
                a,b=pair(key)
                c,m,h=map(int,key.split('_'))
                acc,num=test(train,(a,b))
                p,q=coeff(a,a).real,coeff(b,b).real
                disc=(p+q)**2-4*abs(coeff(a,b))**2
                disc[0]=(p[0]-q[0])**2
                opt=.5+.25*np.sqrt(disc.clip(0)).sum()
                full=[abs(table[key][s,label]) for s in 'AB']
                bound=.5*(1+np.sqrt(-np.expm1(logF(*full))))
                assert .5-1.e-9<=acc<=opt+2.e-9
                yield dict(case=label,size=size,cells=c,modes=m,refine=h,blocks=num,accuracy=acc,
                           optimum=opt,number_bound=bound,advantage=acc-bound)
if __name__=='__main__':
    assert __debug__
    gen='--write' in sys.argv
    rows=list(build(Path(sys.argv[1]) if gen else root))
    if gen:
        with (root/'witness.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with (root/'witness.csv').open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            for k,v in a.items():
                assert v==b[k] if k=='case' else np.isclose(v,float(b[k]),rtol=1.e-7,atol=2.e-10)
    for label in ['lower','middle','upper','nominal']:
        print(label,[(size,round(min(x['advantage'] for x in rows if x['size']==size and x['case']==label),7))
               for size in [2,4,8,16,32,64,128,256]])
    print('Frozen tests passed',len(rows))
