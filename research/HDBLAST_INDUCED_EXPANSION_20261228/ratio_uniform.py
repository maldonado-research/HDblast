"""Independent check of the change in expansion across two fixed radii."""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import make_interp_spline

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from independent import run, sources, endpoint


def cases():
    for case in ('re','band'):
        for src in 'BA':
            yield src,case


def alternate_k(history,radius):
    j=np.searchsorted(history[:,4],radius)
    h=history[j-6:j+6]
    return make_interp_spline(h[:,4],h[:,24],k=5)(radius)


def ratio(src,case,eps=1.e-4,solver=run):
    n=np.arange(1.,129.)
    direction={'re':n==10,'band':n<=64}[case]/n
    pair=[]
    for sign in (1,-1):
        history=solver(320,*sources[src],end=.397,squeeze=sign*eps*direction)
        # Evaluate after release at common radii in the two full histories.
        lo,hi=(endpoint(history,r) for r in (3.5,4.))
        v,w=lo[[0,6]],hi[[0,6]]
        a=100*(w[0]/v[0]-1)
        b=100*((w[0]-w[1])/(v[0]-v[1])-1)
        alt=100*(alternate_k(history,4.)/alternate_k(history,3.5)-1)
        pair.append([v[0],w[0],a,b,alt])
    y=np.array(pair)
    kl,kh,f,g,alternate=y.mean(axis=0)
    dl,dh,df,dg,dalt=(y[0]-y[1])/(2*eps)
    assert abs(alternate-f)<1.e-10 and abs(dalt-df)<3.e-9
    exact=100*(dh*kl-kh*dl)/np.prod(y[:,0])
    assert abs(df-exact)<5.e-10
    return dict(source=src,case=case,cells=320,modes=128,epsilon=eps,
                k_lo=kl,k_hi=kh,mean_percent=f,integrated_percent=g,
                dk_lo=dl,dk_hi=dh,dpercent=df,integrated_dpercent=dg)


if __name__=='__main__':
    with (root/'ratio_uniform.csv').open() as f:
        records=list(csv.DictReader(f))
    for cfg,expected in zip(cases(),records,strict=True):
        print('Uniform-radius expansion ratio',*cfg,flush=True)
        row=ratio(*cfg)
        assert row.keys()==expected.keys()
        for key,value in row.items():
            if isinstance(value,str):
                assert value==expected[key]
            else:
                assert np.isclose(value,float(expected[key]),rtol=1.e-5,atol=3.e-10),(key,value,expected[key])
    print('Uniform-radius expansion ratios passed')
