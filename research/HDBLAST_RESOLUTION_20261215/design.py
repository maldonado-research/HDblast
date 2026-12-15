"""Forward probabilities and fixed-sample likelihood tests on detected pairs."""
import argparse
import csv
from math import ceil, log1p
from pathlib import Path
import runpy

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import binom

ROOT = Path(__file__).resolve().parent
solver = runpy.run_path(str(ROOT / 'projector.py'))
PPM = (1-solver['V'])*1e6
TESTS = {'1.2': [1.2], '1.374': [1.374], '1.7935': [1.7935],
         'bands': [1.055,1.188,1.366,1.557,1.728]}
WIDTH = [0., .01, .025, .05, .1, .2, .4]
CAP = 10**9


def decision(n, p, q):
    """Minimum equal-prior average error, and count threshold for larger p."""
    a,b = sorted((p,q))
    assert 0 < a <= b < 1
    if n == 0 or a == b:
        return .5, 0
    l0 = log1p((b-a)/(1-b))
    l1 = log1p((b-a)/a)
    k = ceil(n*l0/(l0+l1))
    return .5*(binom.sf(k-1,n,a)+binom.cdf(k-1,n,b)), k


def samples(p,q):
    lo,hi = 0,1
    while decision(hi,p,q)[0] > .05:
        if hi == CAP:
            return -1,-1,-1
        lo,hi = hi,min(2*hi,CAP)
    while hi-lo > 1:
        k = (hi+lo)//2
        if decision(k,p,q)[0] <= .05:
            hi=k
        else:
            lo=k
    error = decision(hi,p,q)[0]
    before = decision(lo,p,q)[0]
    assert error <= .05 < before
    return hi,error,before


def test_decision():
    for p,q in [(.01,.02),(.33,.34),(.3,.95),(.5,.5),(.9,.03)]:
        for n in [1,13,40,80]:
            x=np.arange(n+1)
            direct=.5*np.minimum(binom.pmf(x,n,p),binom.pmf(x,n,q)).sum()
            assert abs(direct-decision(n,p,q)[0]) < 1e-13


def tails(model, edges, width, order):
    if width == 0:
        return np.array([model.tail(e) for e in edges])
    splits = {e+j*width for e in edges for j in (-6,-2,0,2,6)
              if 0 < e+j*width < solver['S_MAX']}
    s,w = model.rule(order, splits)
    assert abs(w.sum(axis=1)-1).max() < 2e-11
    return ndtr((s[None,:]-np.array(edges)[:,None])/width)@w.T


def generate(model,order):
    data = []
    for width in WIDTH:
        edges = sum(TESTS.values(),[])
        tab = dict(zip(edges,tails(model,edges,width,order)))
        for label,cuts in TESTS.items():
            p,q = sum((-1)**i*tab[x] for i,x in enumerate(cuts))
            n,error,before = samples(p,q)
            data.append([label,width,width*PPM,p,q,n,error,before,
                         n/model.rate.mean() if n>0 else -1])
    return data


def blind_spots(model):
    roots=[]
    for a,b in [(1.1,1.101),(1.2785,1.2795),(1.4845,1.4855),(1.6905,1.6915)]:
        root=brentq(lambda x: np.diff(model.tail(x))[0],a,b)
        assert abs(np.diff(model.tail(root))[0])<1e-11
        roots.append(root)
    return roots


def main(write):
    test_decision()
    a = generate(solver['build'](36,28),32)
    fine = solver['build']()
    b = generate(fine,48)
    print("Numerical blind thresholds",blind_spots(fine))
    for x,y in zip(a,b):
        np.testing.assert_allclose(x[3:5],y[3:5],atol=1e-13,rtol=1e-10)
        assert x[5] == y[5],(x,y)
    path=ROOT/'design.csv'
    names='test,width,ppm,plus,minus,n,err,prev,incidents'.split(',')
    if write:
        with path.open('w',newline='') as f:
            out=csv.writer(f,lineterminator='\n')
            out.writerow(names)
            for row in b:
                out.writerow([row[0]]+[format(value,'.16g') for value in row[1:]])
    with path.open() as f:
        reader=csv.reader(f)
        assert next(reader)==names
        saved=list(reader)
    assert len(saved)==len(b)
    for row,ref in zip(saved,b):
        assert row[0]==ref[0] and int(row[5])==ref[5]
        np.testing.assert_allclose(np.array(row[1:],float),ref[1:],rtol=1e-10,atol=1e-12)
    print("Verified",len(b),"measurement configurations")


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    main(parser.parse_args().write)
