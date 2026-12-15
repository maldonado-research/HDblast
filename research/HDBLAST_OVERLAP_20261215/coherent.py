"""Exact rational checks for coherent.md, relying on the connection estimates."""
from fractions import Fraction as F
from math import isqrt

N, DARK = 160, 157
B0, B1 = F('1.477'), F('1.478')
K = F('.99979')
G, MU = F('5.1e-7'), F('.01')
SMALL, EXTRA, PRE = F('.0001'), F('.007'), F('.07')
TICK = 10**8


def down(x):
    return F((x*TICK).__floor__(),TICK)


def roots(x):
    """Outward rational bounds on a square root."""
    k = isqrt(x.numerator*TICK**2//x.denominator)
    a, b = F(k,TICK), F(k+1,TICK)
    assert 0 <= a <= b and a*a <= x < b*b
    return a, b


def volume(a):
    return 2*(a**3-1)/(3*N*B0)


def extra(delta):
    ell = 2*delta/(2-delta)          # R_m - 1
    return 9*ell/4 + 6*ell*(F('.786')+ell/4) + F('.006')


def background_and_refill():
    assert K*K < F('.9996')
    for a, qfloor in ((6,46), (10,58), (12,60)):
        lower = 399*a-(F(a**4-1,4)-(a-1))/(3*B0)
        assert lower > qfloor**2
        print('Background',a,'Y above',float(lower))
    # Integral of the momentum bound up to the crossing at y.
    # On each interval I(y)=const + slope*(y^3-left^3).
    integral = F(0)
    for left, right, floor in [(1,6,20),(6,10,46),(10,16,58)]:
        slope = F(20,floor)
        # y I'(y)-I(y) increases on each piece.
        assert 3*slope*left**3 > integral
        integral += slope*(right**3-left**3)
    upper = EXTRA+F('.59')*MU**2*SMALL*integral/(20*G*K*16)
    assert extra(SMALL) < EXTRA and upper < F('.066') < PRE
    print('Pre-jump dark trace below',float(upper))


def injected(steps=64):
    # t = a^(3/2), endpoints t = 1 and 64. All steps use upper volume
    # for the adverse correction and lower volume for the injection.
    zlow = F(0)
    for j in range(63*steps):
        t0, t = 1+F(j,steps), 1+F(j+1,steps)
        vupper = 2*(t*t-1)/(3*N*B0)
        dv = 2*(t*t-t0*t0)/(3*N*B0)
        dlower = dv*K**3*B0/B1
        candidate = zlow+DARK*dv
        jlow = 399-(candidate+3*vupper)/2
        assert jlow > 0
        z = B0*jlow/(20*t)
        poly = F(1)
        for k in range(8,0,-1):
            poly = 1+poly*z/k
        slow = 1-1/poly
        lower = roots(slow*(DARK-3-PRE))[0]
        upper = roots((1-slow)*PRE)[1]
        inj = max(F(0),lower-upper)**2
        assert 0 <= inj <= DARK
        new = down(zlow+dlower*inj)
        assert zlow <= new <= candidate
        zlow = new
    print('Cumulative post-jump dark count above',float(zlow))
    assert zlow > F('561.39')
    return zlow


def primitive(a):
    return 3*a**5-5*a**3+2


def check_exclusions(zlow):
    # All shells through the large-spread deadlines and through a=16
    # for every smaller spread.
    for exponent, a in [(1,12), (2,19), (3,30), (4,16)]:
        delta = F(1,10**exponent)
        budget = primitive(10)+F(20,58)*(primitive(a)-primitive(10))
        total = (3+extra(delta))*volume(a)+F('.00515')*delta*budget
        assert total < 399
        print('All shells',delta,a,'loss plus bright capacity',float(total))
    room = zlow-400-volume(16)*EXTRA
    assert room > F('161.30') and 5013*SMALL*255 < room
    print('Dispersion budget above',float(room))
    for exponent, a in [(4,91), (5,197), (6,424)]:
        delta = F(1,10**exponent)
        value = primitive(16)+5*255*(a**3-16**3)
        budget = primitive(12)+F(20,60)*(value-primitive(12))
        loss = F('.0049')*delta*budget
        assert loss < room
        print('Early momentum',delta,a,'dispersion ceiling',float(loss))
    for exponent, a in [(8,3861), (10,83203), (12,1792561)]:
        delta = F(1,10**exponent)
        squared = (66840*delta)**2*a**3
        assert squared < room**2
        print('First contact',delta,a,'dispersion ceiling',float(roots(squared)[1]))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    background_and_refill()
    check_exclusions(injected())
