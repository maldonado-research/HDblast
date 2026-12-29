"""Arithmetic for the protected pair and inclusive resonant odd-count test."""
from fractions import Fraction as F
from collections import defaultdict
import csv, sys
from math import factorial
from pathlib import Path

root=Path(__file__).resolve().parent
prior=root.parent/'HDBLAST_PROBE_20261229'


def read(name):
    with (root/name).open() as f:
        yield from csv.DictReader(f)


def key(r):
    return r['run'],r['stage']


def floor(v):
    return f'{int(v*10**9)/10**9:.9f}'


def calc():
    a=defaultdict(lambda:[F(0) for _ in range(5)])
    for r in read('weights.csv'):
        x,t,z=(int(r[k]) for k in ['t1','t2','t3'])
        p=F(r['p'])
        assert p>=0
        w=a[key(r)]
        if t+2*z==2:
            assert t==2 and z==0
            w[0]+=p
        if t+2*z<=4 or x+t+z<=2:
            w[1]+=p
        w[2]+=p*(x+1)*t*z
        w[3]+=p*2*(x+1)*z*(z-2)/11
        w[4]+=p*(3*x+t+z)**2*(t+2)*(t+4)/4
    co={(r['run'][:-4],r['stage']):r for r in read(prior/'correlations.csv') if r['run'].endswith('_150')}
    ob={key(r):r for r in read('obstruction.csv')}
    m={key(r):r for r in read('moments.csv')}
    c=sum((-1)**j*F(18,25)**(2*j)/factorial(2*j) for j in range(6))
    max_thermal=F(16,729)
    max_coherent=1/(2*sum(F(2)**j/factorial(j) for j in range(20)))
    for k,(w,even,pX,pY,pJ) in a.items():
        assert 0<=w-F(ob[k]['pair_weight'])<F(1,10**10)
        assert 0<w<even<1
        def gap(b):
            return (w-b*(1-even))/(1+b)
        tg=max(w-max_thermal,gap(F(1024,19683)))
        cg=max(w-max_coherent,gap(F(5,32)))
        assert tg>F(48,1000) and cg>F(2,1000)
        x,y,j,f,i=(F(m[k][l]) for l in ('X','Y','J','F','I'))
        assert 0<pX<x and 0<pY<y and 0<pJ<j
        assert abs(f-F(co[k]['forward']))<F(1,10**8)
        assert abs(i-F(co[k]['reverse']))<F(1,10**8)
        odd=F(co[k]['odd'])
        rate=odd+x+y
        ratio=c*c*j/rate
        assert ratio>12
        yield dict(run=k[0],stage=k[1],pair=floor(w),even=floor(even),
                   thermal=floor(tg),coherent=floor(cg),
                   X60=floor(pX),Y60=floor(pY),J60=floor(pJ),
                   odd_inclusive=floor(rate),ratio=floor(ratio))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use assertions')
    rows=list(calc())
    if '--write' in sys.argv:
        with (root/'higher.csv').open('w',newline='') as f:
            out=csv.DictWriter(f,rows[0],lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    assert len(rows)==12 and rows==list(read('higher.csv'))
    print('Higher-level pair and leading coefficient checks',len(rows),'rows')
