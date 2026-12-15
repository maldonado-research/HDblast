"""Rational margin checks for connection.md, using the earlier shell bounds."""
from fractions import Fraction as F

N = 160
BETA = F('1.477')                       # lower bound
G = F('5.1e-7')
MU = F('.01')
KAPPA = F('.99979')                     # lower bound
EPS = F('.00002041')
SMALL = F('.0001')
CEILING = F('.007')
RESERVE = 2*F(157,160)*(399-111)-400
LARGE_ROWS = [(1,12), (2,19), (3,30)]
SMALL_ROWS = [(4,91), (5,197), (6,424), (8,3861), (10,83203), (12,1792561)]


def volume(a):
    return 2*(a**3-1)/(3*N*BETA)


def extra(delta):
    # Bound log R by R-1 and pi/4 by 0.786.
    ratio = (2+delta)/(2-delta)
    ell = ratio-1
    area = F('.786')+ell/4
    small_terms = (N*EPS/4 + 3*N*EPS*area/2
                   + 9*ell*EPS/8 + N*EPS*area/4)
    assert small_terms < F('.006')
    drift = 9*ell/4
    return drift + 6*ell*area + F('.006')


def primitive(a):
    return 3*a**5-5*a**3+2


def coefficients():
    assert KAPPA**2 < 1-4*MU**2
    assert 40*G/KAPPA < EPS
    assert F(22,7)/4 < F('.786')
    for delta, rho, coeff in [(F('.1'), F('.62'), F('.00515')),
                               (SMALL, F('.59'), F('.0049'))]:
        ratio = (2+delta)/(2-delta)
        assert F(54,156)*ratio < rho**2
        assert rho*MU**2/(5*N*BETA*G*20) < coeff
    assert extra(SMALL) < CEILING
    assert RESERVE == F('165.2')
    assert volume(16)*3*F('.59')*MU/(2*G) < 200520


def large_spreads():
    for power, a in LARGE_ROWS:
        delta = F(1,10**power)
        loss = F('.00515')*delta*primitive(a) + volume(a)*extra(delta)
        assert loss < 384
        print('Capacity', delta, a, 'loss ceiling', float(loss))


def small_spreads():
    # The original comparison J(16)<111 uses this incoming threshold.
    pre = F(3,N) + 3*MU**2*SMALL*255/(2*N*KAPPA*G*20) + CEILING/N
    assert pre < F('.025')
    room = RESERVE-volume(16)*CEILING
    assert 5013*SMALL*255 < room
    print('Incoming ceiling', float(pre), 'remaining dispersion budget', float(room))
    for power, a in SMALL_ROWS:
        delta = F(1,10**power)
        if power <= 6:
            total = primitive(16)+5*255*(a**3-16**3)
            budget = primitive(10)+F(20,58)*(total-primitive(10))
            assert F('.0049')*delta*budget < room
        else:
            assert (66840*delta)**2*a**3 < room**2
        print('Verified small spread', delta, a)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    coefficients()
    large_spreads()
    small_spreads()
