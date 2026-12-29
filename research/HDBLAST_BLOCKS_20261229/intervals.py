"""Aggregate the partial propagation and enclose all omitted number blocks."""
import csv,sys
from collections import defaultdict
from functools import lru_cache
from math import fsum
from pathlib import Path
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
from dark import limits,read


@lru_cache(None)
def dimension(n,e):
    # Coefficient in (N,E-N) graded invariant ring including level one.
    g={(0,0):1}
    for size,cost in [(1,0),(2,4),(3,6),(4,8),(2,2),(3,4),(4,6),(5,8)]:
        for k in range(size,n+1):
            for j in range(cost,e-n+1,2):
                g[k,j]=g.get((k,j),0)+g.get((k-size,j-cost),0)
    return g.get((n,e-n),0)


def included(n,e):
    return n<=30 or (n<=44 and dimension(n,e)<=2000)


def results():
    tail=defaultdict(lambda:defaultdict(dict))
    coh=defaultdict(lambda:defaultdict(dict))
    for r in read(root/'weights.csv'):
        a,b,c=[int(r[f't{i}']) for i in (1,2,3)]
        n,e=a+b+c,a+2*b+3*c
        if not included(n,e):
            tail[r['run'],r['stage']][n,e][a]=float(r['p'])
    for r in read(root/'high.csv'):
        n,e=int(r['N']),int(r['E'])
        if not included(n,e):
            coh[r['run'],r['stage']][n,e][int(r['left']),int(r['right'])]=float(r['re'])
    counts=defaultdict(dict)
    for r in read(root/'counts.csv'):
        v=counts[r['run'],r['stage'],r['mode'],float(r['theta'])]
        n=int(r['N'])
        assert n not in v and float(r['odd'])>=-1.e-13
        v[n]=float(r['odd']),float(r['delta'])
    assert len(counts)==216 and all(len(t)==961-454 for t in tail.values())
    for r in read(root/'dark.csv'):
        key=r['run'],r['stage']
        mode=r['mode']
        mass,protected,lo,hi=map(fsum,zip(*(limits(n,e,p,coh[key][n,e],mode)
                                      for (n,e),p in tail[key].items())))
        missing=float(r['mass_over_60'])+mass
        extra=missing-protected
        low,high=lo+float(r['delta_min_tail_60']),hi+float(r['delta_max_tail_60'])
        assert 0<extra<=float(r['odd_max_tail_30']) and low<=0<=high
        for j in range(1,7):
            theta=j/20
            v=counts[*key,mode,theta]
            assert set(v)==set(range(0,45,2))
            odd,delta=map(fsum,zip(*v.values()))
            assert 0<odd<=odd+extra<=float(r['odd_max'])+1.e-12
            assert float(r['delta_min'])-1.e-12<=delta+low<=delta+high<=float(r['delta_max'])+1.e-12
            yield dict(run=key[0],stage=key[1],mode=mode,theta=theta,covered=1-missing,
                       odd_min=odd,odd_max=odd+extra,delta_min=delta+low,delta_max=delta+high)


if __name__=='__main__':
    assert __debug__
    rows=list(results())
    target=root/'paths.csv'
    if '--write' in sys.argv:
        with target.open('w',newline='') as f:
            out=csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    for a,b in zip(rows,read(target),strict=True):
        for k,v in a.items():
            if isinstance(v,str):
                assert v==b[k]
            else:
                assert abs(v-float(b[k]))<1.e-12
    print(len(rows),'omitted-block intervals checked')
