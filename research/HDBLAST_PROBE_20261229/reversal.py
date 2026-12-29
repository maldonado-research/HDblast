"""Exact-decimal covariance tests for nonnegative translated detector windows."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import csv
import sys

root=Path(__file__).resolve().parent
L=F(3,50)
D=F(6,25)
scale=10**8


@lru_cache(None)
def trig(x,odd):
    """Taylor center with a global absolute remainder for 0<=x<=1.8."""
    assert 0<=x<=F(9,5)
    return sum((-1)**(k//2)*x**k/factorial(k) for k in range(odd,19,2))


err=F(9,5)**19/factorial(19)


def lower(x):
    return (x*scale//1)/scale


def upper(x):
    return -lower(-x)


def certify(name,p,q):
    # K(t,t') = h(t-t') + f(t+t'), with h even.
    terms=[]
    h0=curvature=lo=hi=lip=err0=err1=F(0)
    offset=int(name.split('_')[0][-1])
    for n in range(1,len(p)+1):
        Q,P,C=[x-y for x,y in zip(p[n],q[n],strict=True)]
        a,b,c=(n*n*Q+P)/2,(n*n*Q-P)/2,n*C
        lo+=a-max(0,a)*(n*L)**2/2
        hi+=a-min(0,a)*(n*L)**2/2
        h0+=a
        curvature+=n*n*abs(a)
        terms.append((n,b,c))
        lip+=n*n*(abs(b)+abs(c))
        err0+=err*(abs(b)+abs(c))
        err1+=err*n*(abs(b)+abs(c))

    def f(x):
        return sum(b*trig(n*x,0)+c*trig(n*x,1) for n,b,c in terms)

    def slope(x):
        return sum(n*(c*trig(n*x,0)-b*trig(n*x,1)) for n,b,c in terms)

    # Simultaneous time shifts multiply f' by two.
    sign=2*offset-1
    step=F(1,200)
    margin=min(sign*slope((2*j+1)*step/2) for j in range(120))-lip*step/2-err1
    assert margin>0,name
    early=lo+f(0 if offset else 2*L)-err0
    late=lo+f(2*D)-err0 if offset else hi+f(2*D)+err0
    assert early>0 and sign*late>0,name
    left=right=''
    if not offset:
        assert margin>L*curvature/2
        # Enclose the zero of K(t,t) from both sides on a decimal grid.
        l,r=int(L*scale),int(D*scale)
        assert h0+f(2*L)>err0 and h0+f(2*D)<-err0
        while r-l>1:
            m=(l+r)//2
            v=h0+f(F(2*m,scale))
            assert abs(v)>err0
            if v>0:
                l=m
            else:
                r=m
        left=(l-int(L*scale))/scale
        right=r/scale
    return dict(run=name,early_lower=lower(early),late_bound=lower(late) if offset else upper(late),
                direction=sign,shift_margin=lower(2*margin),first_possible=left,last_possible=right)


def evaluate():
    states=defaultdict(dict)
    with (root/'moments.csv').open() as f:
        for r in csv.DictReader(f):
            k=r['run']
            if k.startswith('B10b') and k.endswith('_150'):
                states[k,r['stage']][int(r['n'])]=tuple(F(r[c]) for c in ('Q','P','C'))
    out=[]
    for (name,stage),p in states.items():
        if stage=='pulse':
            out.append(certify(name,p,states[name,'ground']))
    return out


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rows=evaluate()
    path=root/'reversal.csv'
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w=csv.DictWriter(f,rows[0],lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open() as f:
        for a,b in zip(rows,csv.DictReader(f),strict=True):
            assert {k:str(v) for k,v in a.items()}==b
    for i in (-1,1):
        cases=[r for r in rows if r['direction']==i]
        print(i,len(cases),'min margins',
              [min(abs(r[k]) for r in cases) for k in ('early_lower','late_bound','shift_margin')])
