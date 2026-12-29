"""Check the four higher-mode and detuned coefficients in Cartesian variables."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from local import h, inner, radial


def average(*polys):
    # Each dictionary key lists one coordinate index per factor.
    total = 0
    for items in product(*(p.items() for p in polys)):
        total += prod(w for _, w in items)*moment(tuple(sorted(sum((s for s,_ in items), ()))))
    return total


@lru_cache(None)
def moment(indices):
    counts = Counter(indices)
    if any(n%2 for n in counts.values()):
        return Q(0)
    return Q(prod(prod(range(1,n,2)) for n in counts.values()),
             prod(range(4,4+len(indices),2)))


def gaunt():
    # b harmonics are normalized. P_alpha are integer quadratic forms,
    # normalized c harmonics are sqrt(12/h_alpha) P_alpha.
    b = {(i+1): {(i,):2} for i in range(4)}
    c = {}
    for k,d in enumerate(((3,-1,-1,-1),(0,2,-1,-1),(0,0,1,-1)), 5):
        c[k] = {(i,i):v for i,v in enumerate(d) if v}
    for k,(i,j) in enumerate(((i,j) for i in range(4) for j in range(i+1,4)),8):
        c[k] = {(i,j):2}
    # One normalized zonal harmonic from each initially vacant level.
    d = {(0,)*3:8,(0,):-4}
    e = {(0,)*4:16,(0,)*2:-12,():1}
    assert average(d,d) == average(e,e) == 1
    hc = {k:h[k-5] for k in c}
    for i,j in product(c,repeat=2):
        assert 12*average(c[i],c[j]) == (hc[i] if i == j else 0)
    X,Y,Xd,Yd = [],[],[],[]
    for i,j in product(b,c):
        X.append(((0,), (i,j), average(b[i],c[j],d)/hc[j]))
        for k in b:
            Xd.append(((0,k), (i,j), average(b[k],b[i],c[j])/hc[j]))
    for i,j in product(c,repeat=2):
        Y.append(((0,), (i,j), average(c[i],c[j],e)/(hc[i]*hc[j])))
        for k in c:
            Yd.append(((0,k), (i,j), average(c[k],c[i],c[j])/(hc[i]*hc[j])))
    return tuple([term for term in terms if term[2]] for terms in (X,Y,Xd,Yd))


def apply(p, terms):
    out = defaultdict(int)
    for s,w in p.items():
        for creators,(i,j),v in terms:
            n = s[i]*(s[j]-(i==j))
            if not n:
                continue
            q = list(s)
            q[i] -= 1
            q[j] -= 1
            for k in creators:
                q[k] += 1
            out[tuple(q)] += w*n*v
    return out


def check():
    terms = gaunt()
    # Squared prefactors from the field expansion, then degeneracy.
    # Scaled creation variables as in local.py.
    # a† = A/sqrt(2), d3 = sqrt(24) sum P_alpha ∂_C_alpha/h_alpha,
    # d3† = sqrt(6) sum P_alpha C_alpha.
    factors = (Q(24**2*24*16, 16*2*3*1*4*2),
               Q(12**2*24**2*25, 16*3*3*1*5*2),
               Q(24**2*24, 16*2*3*1*2*2),
               Q(12**2*24**2*6, 16*3*3*1*3*2))
    count = 0
    for x,t,z in product((0,2), (0,2,4), (0,2,4,6)):
        p = radial(x,t,z)
        norm = inner(p,p)
        X = (x+1)*t*z
        Y = Q(2*(x+1)*z*(z-2),11)
        expected = (X, Y, Q(t+4,3)*X, Q(3*(z+9),13)*Y)
        q = [apply(p, ops) for ops in terms]
        assert inner(q[2],q[3]) == 0
        for v,k,target in zip(q,factors,expected):
            assert k*inner(v,v) == target*norm
        count += 1
    assert 2*(1-Q(36,100)**2/2)**2 < Q(7,4)  # quadratic alone is too coarse
    lower = 1-Q(9,25)**2/2+Q(9,25)**4/24-Q(9,25)**6/720
    assert 2*lower**2 > Q(7,4)
    print(count, "radial inputs passed all four matrix-element and orthogonality checks")


if __name__ == "__main__":
    assert __debug__
    check()
