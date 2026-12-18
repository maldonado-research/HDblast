"""Exact finite examples for radial energy, angular pressure and shell bounds."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def root_upper(square, unit=10**24):
    """Outward upper endpoint with error at most 1/unit."""
    n = isqrt(square*unit**2//1)
    return Q(n+int(n*n < square*unit**2), unit)


def kinetic():
    # Components are in the local radial and three tangential directions.
    # Entries at the same radius may correspond to distinct angular cells.
    speeds = [(1,0,0,0), (0,0,0,0), (Q(3,5),Q(4,5),0,0),
              (-Q(1,2),0,0,0), (0,0,Q(1,3),Q(2,3)), (0,0,0,-1)]
    cases = 0
    for a,b,c in product(speeds,repeat=3):
        E=P=W=G=J=Q(0)
        for r, streams in [(1,[(Q(1),a),(Q(1,2),b)]),
                           (2,[(Q(2),c)]),(3,[(Q(7,2),speeds[0])])]:
            rho = sum(m for m,v in streams)
            j = [sum(m*v[i] for m,v in streams) for i in range(4)]
            diagonal = [sum(m*v[i]**2 for m,v in streams) for i in range(4)]
            norm2 = rho**2-sum(u*u for u in j)
            assert norm2>=0 and rho*diagonal[0]>=j[0]**2
            J += root_upper(norm2)
            E += rho
            P += j[0]
            W += sum(diagonal)
            G += sum(diagonal[1:])/r
        assert 0<=P<=E and E*W>=P**2
        # Allow only the three outward square-root roundings.
        assert max(J-Q(3,10**24),0)**2 <= E**2-P**2
        for H in (0,Q(1,3),2):
            Edot,Pdot = -H*W, -H*P+G
            assert E*Edot-P*Pdot == -H*(E*W-P**2)-P*G <= 0
            cases += 1
    return cases


def shell():
    # Normalize E_shell=1, write p_s/sigma as w.
    cases = 0
    for i,j,R,H in product(range(-19,20),range(-10,11),(Q(1,3),1,3),(0,Q(1,4),1)):
        v, w = Q(i,20),Q(j,10)
        tangential = 3*w*(1-v**2)
        energy_term = -H*(v*v+tangential)
        momentum_term = -H*v+tangential/R
        contribution = energy_term-momentum_term
        expected = (H*v-3*(H+Q(1,R))*(1+v)*w)*(1-v)
        assert contribution==expected
        assert contribution <= (7*H+Q(6,R))*(1-v)
        if w>=0:
            assert contribution<=H*(1-v)
        cases+=1
    return cases


def examples():
    for q,threshold in [(Q(1,2),Q(1,4)),(Q(9,10),Q('4.05')),(Q(99,100),Q('49.005'))]:
        assert threshold == q*q/(2*(1-q))
        for dx in [Q(-1,10000),0,Q(1,10000)]:
            x = threshold+dx
            assert ((x+q)**2<=x*x+2*x)==(dx>=0)
    # At constant f/m=4 the crossing example has local norm 3m.
    m = [Q(1,2),Q(3,7),Q(1,3)]
    F,M = 4*sum(m),sum(m)
    J = sum(root_upper((5*w)**2-(4*w)**2,42) for w in m)
    assert J==3*M and J*J==M*M+2*M*F
    # Inward counterexample to dropping P0 >= 0. Radial speed -3/5
    # and transverse speed 4/5 on a unit-radius cell, with H=0.
    P,G = -Q(3,5), Q(16,25)
    assert -P*G>0


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    examples()
    print('Thresholds, crossing equality and inward control passed')
    print(kinetic(),'kinetic balances and',shell(),'shell stress contributions passed')
