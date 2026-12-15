"""Integer verification for every finite multiplicity n >= 16.

Proves the signs for all discrete step counts, then brackets the continuous
time crossings by exact Poisson sums. See crossing.md for the argument.
"""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
exact = run_path(str(HERE.parent/'HDBLAST_TRANSFER_20261215'/'grid_exact.py'))
support = run_path(str(HERE/'stationary.py'))
S = exact['S']
A = 1 << 26
B = 1 << 32
LAST = 160
START, LIMIT = 16, 1024
# Last position holds a single enclosure for all n >= LIMIT.
NS = np.arange(START, LIMIT, dtype=np.int64)
ERROR = 5200                       # units 1/A, per expected value
assert 20*A*B < (1 << 63)
assert A*F(320,S)+2+LAST*(1+A*F(32*20*3,B)) < ERROR


def ceil(p, q):
    return -((-p)//q)


def index(v):
    return np.asarray(v, dtype=np.int64)


class Graph:
    def __init__(self, scattering):
        bath = self.bath = support['Bath'](exact, scattering)
        self.start = bath.start
        self.active = sorted(support['reachable'](self.start, bath.rows, lambda j: True))
        self.weight = bath.weights
        self.unit = bath.h
        self.err = 32*(self.unit//S)
        # rounding and weight intervals are checked also on disconnected sites
        table = {w: [bath.rounded(int(n), w) for n in NS] for w in set(self.weight)}
        self.d = index([table[w] for w in self.weight])
        assert self.d.min()>=2 and self.d.max()<2048
        assert (self.d[self.start]==NS).all()

        links = []
        for i,row in enumerate(bath.rows):
            for j,h in row:
                # P_ij = h^2/(1+4h^2) before restricting the labels.
                lo = B*h*h//(S*S+4*h*h)
                hi = ceil(B*(h+1)**2, S*S+4*(h+1)**2)
                assert 0 < lo <= hi <= lo+2
                links.append((i,j,lo,hi))
        self.i,self.j,self.lo,self.hi = index(links).T
        self.first = np.r_[0, 1+np.flatnonzero(np.diff(self.i))]
        self.rows = self.i[self.first]
        assert len(self.rows)==len(set(self.i))
        assert np.add.reduceat(self.hi,self.first).max()<B
        assert max(map(len,bath.rows))<=32
        _,_,_,obs = exact['system'](scattering)
        self.labels = [index([v*A//S for v in label]) for label in
                       (obs[6], obs[0], obs[2])]
        # The third observable is energy REMAINING in the donors.
        for values in self.labels:
            assert min(values)>=0 and max(values)<20*A

    def iterate(self, values, down, up, mask):
        """Backward step. For an interval, choose each extreme by slope."""
        v = np.broadcast_to(values[:,None], (len(values),down.shape[1])).copy()
        result = []
        for k in range(LAST+1):
            result.append(v[self.start].copy())
            if k==LAST:
                break
            diff = v[self.j]-v[self.i]
            coeff = down if up is None else np.where(diff>=0,down,up)
            inc = np.add.reduceat(coeff*diff, self.first, axis=0)
            v[self.rows] += inc//B
        # For any additional steps use stochasticity on accessible sites.
        if mask is None:
            u = v[self.active]
            low, high = u.min(axis=0), u.max(axis=0)
        else:
            low = np.where(mask,v,20*A).min(axis=0)
            high = np.where(mask,v,0).max(axis=0)
        result.extend([low,high])
        return index(result)

    def aligned(self, values):
        # Each layer has a fixed induced graph. The last n column is
        # treated by integrating the nominal step function plus a bound.
        knots = sorted(set(min(w,self.unit) for w in self.weight))
        rank = {w:i for i,w in enumerate(knots)}
        levels = index([rank[min(w,self.unit)] for w in self.weight])
        exists = levels[:,None]>=np.arange(len(knots))[None,:]
        edges = exists[self.i] & exists[self.j]
        active = np.zeros_like(exists)
        active[self.active] = exists[self.active]
        v = self.iterate(values,self.lo[:,None]*edges,None,active)
        cells = index([[self.bath.rounded(int(n),w) for n in NS] for w in knots])
        count = np.diff(cells,axis=0,prepend=0)
        assert count.min()>=0 and (count.sum(axis=0)==NS).all()
        finite = (v@count)//NS
        left,right = [],[]
        for row in v.tolist():
            area = sum((b-a)*x for a,b,x in zip([0]+knots,knots,row))
            variation = sum(abs(y-x) for x,y in zip(row,row[1:]))
            # Move each true knot by at most err/unit for the integral.
            # Bound midpoint error at true knots separately via variation.
            gap = ceil(variation,2*LIMIT)+ceil(331*20*A*self.err,self.unit)
            left.append(area//self.unit-gap)
            right.append(ceil(area,self.unit)+gap)
        return (np.column_stack([finite,index(left)]),
                np.column_stack([finite,index(right)]))

    def fresh(self, values):
        batches = []
        for col in range(0,len(NS),96):
            d = self.d[:,col:col+96]
            a,b = d[self.i], d[self.j]
            probs = (self.lo[:,None]*np.minimum(a,b))//a
            # Two integer floors and the initial amplitude rounding
            # keeps the absolute probability error below 3/B.
            batches.append(self.iterate(values,probs,None,None))
        finite = np.concatenate(batches,axis=1)
        lower,upper = [],[]
        for i,j,lo,hi in zip(self.i,self.j,self.lo,self.hi):
            wi,wj = self.weight[i],self.weight[j]
            e = self.err+ceil(self.unit,2*LIMIT)
            assert min(wi,wj)>e
            lower.append(int(lo)*min(wi+e,wj-e)//(wi+e))
            upper.append(ceil(int(hi)*min(wi-e,wj+e),wi-e))
        a,b = index(lower)[:,None],index(upper)[:,None]
        assert 0 < a.min() and (a<=b).all() and (b[:,0]<=self.hi).all()
        low = self.iterate(values,a,b,None)
        high = self.iterate(values,b,a,None)
        return np.column_stack([finite,low]),np.column_stack([finite,high])


def endpoint(change, time, sign):
    """Lower bound on the signed difference, without floating point."""
    p,q = (2*time).as_integer_ratio()
    factors = [factorial(LAST)//factorial(k)*p**k*q**(LAST-k)
               for k in range(LAST+1)]
    total = sum(factors)
    tail = F(10**(LAST+1),factorial(LAST+1))/(1-F(10,LAST+2))
    # No state outside 0..20, so conditioning costs at most 40*tail.
    lo = change[0] if sign==1 else -change[1]
    vals = [sum(k*x for k,x in zip(factors,row)) for row in lo[:LAST+1].T.tolist()]
    return F(min(vals),total*A)-40*tail


def verify(off,on,method):
    for col,what in enumerate(('E','N','L')):
        x,y = [getattr(g,method)(g.labels[col]) for g in (off,on)]
        if col==2:
            x,y = y,x
        lo,hi = y[0]-x[1]-2*ERROR, y[1]-x[0]+2*ERROR
        # The final two rows are the min and max for every k > LAST.
        floor = y[0][-2]-x[1][-1]-2*ERROR
        k0 = (8 if method=='aligned' else 9) if col==0 else 4
        print(method,what,'positive from',k0,'minimum and tail',
              lo[k0:LAST+1].min()/A,floor.min()/A)
        assert lo[k0:LAST+1].min()>0 and floor.min()>0
        if col==0:
            assert hi[3:k0].max()<0
            # Zero through k=2 by path length. Exact zeros tighten estimates.
            lo[:3]=hi[:3]=0
            for t,sign in [(F(1),-1),(F(5),1),
                           (F(15,4) if method=='aligned' else F(4),
                            1 if method=='aligned' else -1)]:
                margin=endpoint((lo,hi),t,sign)
                print(' t',t,'signed margin',float(margin))
                assert margin>F('.0005')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run_path(str(HERE/'ties.py'))['check_ties']()
    off,on=Graph(False),Graph(True)
    for rule in ('fresh','aligned'):
        verify(off,on,rule)
    print('All multiplicities and positive times covered')
