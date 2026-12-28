"""Summarize reverse derivatives. The independent audit uses the standard library."""
from pathlib import Path
import argparse
import csv
import numpy as np

root=Path(__file__).resolve().parent
radii=(2.25,2.5,2.75,3.,3.25,3.5,3.75,4.)
center=('k','rho','m','rhoq','kdef','mdef','workdef')
plans={(320,512,1): center+('k_7','k_5','k_4','k_3','k_2','k_1','k_0'),
       (320,128,1): ('k','rho','m','kdef','k_7','k_5','k_4'),
       (640,512,1): ('k','kdef','rho','m','k_7','k_5','k_4'),
       (320,256,1): ('k','kdef','k_7','k_5','k_4'),
       (320,512,2): ('k',)}


def files(base,key,src):
    return base/('_'.join([src,*map(str,key)]))


def norm(g):
    return np.linalg.norm(g)/np.sqrt(2.)


def tables(base):
    pairs,gradients,defects=[],[],[]
    for key,variables in plans.items():
        cells,modes,refine=key
        params=dict(cells=cells,modes=modes,refine=refine)
        values={}
        gs={}
        for src in 'AB':
            path=files(base,key,src)
            mean=np.genfromtxt(path/'mean.csv',delimiter=',',names=True)
            assert tuple(mean['R'])==radii
            values[src]={}
            gs[src]={}
            sample=dict(**params,source=src)
            for name in variables:
                f=path/(name+'.csv')
                g=np.loadtxt(f,delimiter=',',skiprows=1)
                assert g.shape==(modes,2) and np.isfinite(g).all()
                gs[src][name]=g
                i=int(name[2:]) if name.startswith('k_') else 6
                label=name.split('_')[0]
                values[src][name]=mean[label][i]
                for n,(gx,gy) in enumerate(g,1):
                    gradients.append(dict(**sample,quantity=name,n=n,gx=gx,gy=gy))
            for name in center:
                sample[name]=mean[name][6]
            g=gs[src]
            if 'm' in g:
                residual=2*sample['k']*g['k']-2*(1.125+sample['rho'])*g['rho']-g['m']/3.75**4
                sample['junction_sd']=norm(residual)
                sample['corr_k_rho']=(g['k']*g['rho']).sum()/(2*norm(g['k'])*norm(g['rho']))
            for name in ('kdef','mdef','workdef'):
                if name in g:
                    sample[name+'_sd']=norm(g[name])
            defects.append(sample)
        labels=list(variables)
        if 'k_5' in variables and 'k_7' in variables:
            labels.append('shape')
            for src in 'AB':
                g=gs[src]
                y=values[src]
                f=y['k_7']/y['k_5']
                y['shape']=100*(f-1)
                g['shape']=100/y['k_5']*(g['k_7']-f*g['k_5'])
        for name in labels:
            if name.endswith('def'):
                continue
            a,b=[values[s][name] for s in 'AB']
            ga,gb=[gs[s][name] for s in 'AB']
            sa,sb=norm(ga),norm(gb)
            width=np.hypot(sa,sb)
            fa,fb=np.linalg.norm(ga,axis=1),np.linalg.norm(gb,axis=1)
            pairs.append(dict(**params,quantity=name,A=a,B=b,sd_A=sa,sd_B=sb,
                              gap=a-b,scatter=width,ratio=abs(a-b)/width,
                              same=norm(ga-gb),corr=np.clip((ga*gb).sum()/(2*sa*sb),-1.,1.),
                              phase_min=norm(fa-fb),
                              phase_max=norm(fa+fb)))
    return dict(pairs=pairs,defects=defects,gradients=gradients)


def compare(base,write=False):
    for name,rows in tables(base).items():
        p=root/(name+'.csv')
        if write:
            with p.open('w',newline='') as f:
                labels=list(dict.fromkeys(k for row in rows for k in row))
                out=csv.DictWriter(f,labels,lineterminator='\n')
                out.writeheader()
                out.writerows(rows)
        with p.open() as f:
            ref=list(csv.DictReader(f))
        for a,b in zip(rows,ref,strict=True):
            assert a.keys()=={k for k in b if b[k]}
            for k,v in a.items():
                if isinstance(v,str):
                    assert b[k]==v
                else:
                    assert abs(v-float(b[k]))<2.e-10+1.e-5*abs(v),(k,b[k],v)
        print('Compared',len(rows),name)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('folder',type=Path)
    parser.add_argument('--write',action='store_true')
    a=parser.parse_args()
    compare(a.folder,a.write)
