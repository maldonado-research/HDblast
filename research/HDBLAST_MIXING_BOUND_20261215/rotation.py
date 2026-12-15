"""Verify the small-spread extension, after running bound.py.

All nine exclusion tests use rational arithmetic. A separate floating-point
check directly differentiates the normalized vectors in expansion time.
"""
import csv
from fractions import Fraction as F
from math import exp, fsum, hypot, log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
DELTA = F(1, 10**4)
RATIO = (2+DELTA)/(2-DELTA)
DRIFT = F(151, 10**6)
N = 160
VOLUME = F(2*(16**3-1), 3*N) / F('1.477')
RESERVE = 2*F(157, 160)*(399-111)-400
ROWS = [(4,91,'.26'), (5,197,'.04'), (6,424,'.085'),
        (8,3861,'.41'), (10,83203,'.41'), (12,1792561,'.41')]


def large_spreads():
    # 0 <= alpha <= 1/2, hence R^(2 alpha) <= R.
    rho = F('.62')
    assert F(54,156)*F(21,19) < rho**2
    assert rho*F('.01')**2/(5*N*F('1.477')*F('5.1e-7')*20) < F('.00515')
    with (HERE/'limits.csv').open() as stream:
        large = [r for r in csv.DictReader(stream) if F(r["spread"]) > DELTA]
    for r, (power,a) in zip(large, [(1,12),(2,19),(3,30)], strict=True):
        spread = F(1, 10**power)
        assert F(r['spread']) == spread and int(r['excluded_through']) == a
        assert r['test'] == 'capacity'
        ratio = (2+spread)/(2-spread)
        capacity = 2*(a**3-1)/(3*N*F('1.477'))
        total = (F('.00515')*spread*(3*a**5-5*a**3+2)
                 + capacity*F(3,4)*(ratio-1))
        assert total < 384
        print('Verified',r['spread'],a,'loss ceiling',float(total))


def bounds():
    # For every exponent 0 <= alpha <= 1 and every 0 < Delta <= 1e-4.
    for b in (53,54):
        assert RATIO**2 * F(b+1, 3*(b-1)) < F('.59')**2
    assert F(3,2)*(RATIO-1) < DRIFT
    k = F('.99979')
    pre = F(3,N) + 3*F('.01')**2*DELTA*255/(2*N*k*F('5.1e-7')*20)
    assert pre + (DRIFT+F('.60'))/N < F('.025')
    assert RESERVE == F('165.2')
    assert 5013*DELTA*255 + VOLUME*(DRIFT+F('.60')) < RESERVE
    print('Weight ratio bound, drift, incoming ceiling with residual',
          float(RATIO**2), float(DRIFT), float(pre+(DRIFT+F('.60'))/N))

    def primitive(x):
        return 3*x**5 - 5*x**3 + 2

    with (HERE/'limits.csv').open() as stream:
        small = [r for r in csv.DictReader(stream) if F(r["spread"]) <= DELTA]
    for r, (power,a,extra) in zip(small, ROWS, strict=True):
        spread = F(1, 10**power)
        assert F(r['spread']) == spread and int(r['excluded_through']) == a
        allowance = F(extra)
        assert 0 <= allowance <= F('.60')
        room = RESERVE - VOLUME*(DRIFT+allowance)
        assert room > 0
        if power <= 6:
            assert r['test']=='momentum'
            total = primitive(16)+5*255*(a**3-16**3)
            budget = primitive(10)+F(20,58)*(total-primitive(10))
            assert F('.0049')*spread*budget < room
        else:
            assert r['test']=='first crossing'
            assert (66840*spread)**2*a**3 < room**2
        print('Verified',r['spread'],a,'extra loss per shell',extra)


def speed(b, delta, alpha, n):
    """Evaluate the norm of dv/dn using centered velocity factors."""
    r = [1+delta*(j/(b-1)-.5) for j in range(b)]
    p = exp(-n)  # p / mu, placing equality near n = 0
    h = [hypot(p, x) for x in r]
    w = [x*(x/y)**(2*alpha) for x,y in zip(r,h)]
    z = fsum(w)
    factors = [(p/y)**2 for y in h]
    mean = fsum(a*f for a,f in zip(w,factors))/z
    derivative = [alpha*sqrt(a/z)*(f-mean) for a,f in zip(w,factors)]
    return hypot(*derivative)


def check_curves():
    # Only an independent shape and scale check. The analytic bound
    # covers the whole real line, including both omitted tails.
    for b in (53,54):
        for alpha in (0., .5, 1.):
            delta = .0001
            arcs = []
            for steps in (256,512):
                step = 36/steps
                arcs.append(step*fsum(speed(b,delta,alpha,-18+(i+.5)*step)
                                      for i in range(steps)))
            exact_upper = .5*alpha*log((2+delta)/(2-delta))
            assert abs(arcs[0]-arcs[1]) < 1e-13
            assert 0 <= arcs[1] <= exact_upper
            if alpha:
                assert arcs[1] > .5*exact_upper
            print('Block, exponent, arc estimate, ceiling', b, alpha, arcs[1], exact_upper)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    large_spreads()
    bounds()
    check_curves()
