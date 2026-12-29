"""Distance to the convex hull of all unitary images of a given pump state."""
from collections import defaultdict
import csv
from math import fsum, log, ceil
from pathlib import Path
import sys

root = Path(__file__).resolve().parent


def read(name):
    with (root/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def compare(p,q):
    """p and q are sorted initial and target spectra, padded to equal length."""
    assert len(p)==len(q)
    for a in (p,q):
        assert all(x>=y>=0 for x,y in zip(a,a[1:]))
        assert abs(fsum(a)-1)<1e-9
    p,q=([v/fsum(a) for v in a] for a in (p,q))
    gains=[fsum(q[:k])-fsum(p[:k]) for k in range(1,len(p)+1)]
    gains[-1]=0.0  # Equal total mass, including roundoff.
    gap=max(gains)
    k=gains.index(gap)+1
    tv=fsum(abs(x-y) for x,y in zip(p,q))/2
    purity=[fsum(v*v for v in a) for a in (p,q)]
    swap=(purity[1]-purity[0])/2
    assert gap<=tv+1e-13 and swap<=gap+1e-13
    return dict(rank=k,gap=gap,unitary=tv,top=gains[0],initial=purity[0],
                final=purity[1],swap_drop=swap,
                trials=ceil(4*log(20)/swap**2) if swap>1e-7 else 0)


def run():
    assert abs(compare([.6,.3,.1],[.5,.5,0])['gap']-.1)<1e-12
    assert compare([1,0],[.5,.5])['gap']==0
    spectra=defaultdict(list)
    rows=[]
    for r in read('schmidt'):
        a=spectra[r['run'],r['stage']]
        assert int(r['i'])==len(a)
        a.append(float(r['value']))
    for r in read('results'):
        key=r['run']
        stats=compare(*(spectra.pop((key,s)) for s in ('ground','final')))
        assert abs(stats['initial']-float(r['purity0']))<1e-9
        assert abs(stats['final']-float(r['purity']))<1e-9
        if r['g']=='0':
            assert stats['unitary']<1e-10
        rows.append(dict(run=key,**stats))
    assert not spectra
    path=root/'mixing.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    for a,b in zip(rows,read('mixing'),strict=True):
        assert a.keys()==b.keys() and a['run']==b['run']
        for k in a.keys()-{'run'}:
            assert abs(a[k]-float(b[k]))<1.e-11
    print('Verified',len(rows),'spectral comparisons')


if __name__=='__main__':
    run()
