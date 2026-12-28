"""Exact determinant and root brackets for the circular trace diagnostic."""
from fractions import Fraction as Q
from itertools import permutations

if not __debug__:
    raise SystemExit('Keep assertions enabled')

omega = Q(60)
radius = Q(9,5)
cn = 2*Q(3,10**6)*radius**2/63
mu = (63-15)/radius**2
beta = Q(7,1000)**2/cn


def determinant(a):
    total = Q(0)
    for cols in permutations(range(4)):
        term = Q(1)
        for i,j in enumerate(cols):
            term *= a[i][j]
            if sum(k>j for k in cols[:i])%2:
                term = -term
        total += term
    return total


def check(k, lower, upper):
    def poly(p):
        return (p**2-mu)*((p+k)**2+omega**2)+beta*p*(k*(p+k)-omega**2)
    # Equality at five distinct values checks the two quartics exactly.
    for p in (-2,-1,0,1,2):
        a = [[p,-1,0,0],[-mu,p,-beta*k,-beta*omega],
             [0,1,p+k,-omega],[0,0,omega,p+k]]
        assert determinant(a)==poly(p)
    assert poly(Q(lower))<0<poly(Q(upper))
    print('Curvature',k,'positive rate between',lower,'and',upper)


if __name__=='__main__':
    assert Q('3.849')**2<mu<Q('3.850')**2
    check(0,'68.80676','68.80677')
    check(200,'0.11170','0.11171')
