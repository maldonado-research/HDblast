"""Exact checks on the gate, reciprocal work and conditional expansion bound."""
from fractions import Fraction as F
from itertools import product
from math import comb

T, Z, xi = F(9, 8), F(1, 20), F(1, 10000)
mu, angular = 8, 63


def gate():
    # Probability measure -dw on 0 <= x <= 1 for the quintic gate.
    def moment(n):
        return 30 * (F(1,n+3) - F(2,n+4) + F(1,n+5))
    assert moment(0) == 1
    # Linear examples for I in the closing coordinate, without fixing a wave.
    rising = sum(comb(3,n)*moment(n) for n in range(4))
    falling = sum((-1)**n*comb(3,n)*moment(n) for n in range(4))
    assert rising == F(99,28) and falling == F(5,28)
    for j in range(21):
        x = F(j,20)
        w = (1-x)**3*(1+3*x+6*x**2)
        assert w == 1 - 10*x**3 + 15*x**4 - 6*x**5
        assert -30*x**2*(1-x)**2 == -30*x**2 + 60*x**3 - 30*x**4
    return rising, falling


def power():
    # Check the Legendre energy, gate cancellation and signed trace power
    # directly on examples with both signs of motion of one trace component.
    for radius, u, x, v in product((2,4,9), (F(1,2), F(3,2)), (F(0), F(2,5), F(1)), (-2,0,3)):
        kappa = F(7,3)
        phi, cut, width = F(1,200), F(11,2000), F(3,100)
        w = 1 - 10*x**3 + 15*x**4 - 6*x**5
        ws = -30*x**2*(1-x)**2/width
        intensity = (phi/cut)**2
        field = intensity**3
        grad = 6*intensity**2*phi/cut**2
        # Differentiate the full momentum p = Pi + kappa*w*F in eta.
        canonical_prime = -kappa*ws*u*field
        kinetic_prime = canonical_prime+kappa*(ws*u*field+w*radius*grad*v)
        acc = -xi*kappa*w*u*grad/(2*Z*radius**4)
        assert 2*Z*v*acc + xi*u*kinetic_prime/radius**5 == 0
        reduced = kappa*(u**4/4-w*field*u)
        momentum = kappa*(u**3-w*field)
        assert momentum*u-reduced == 3*kappa*u**4/4
        assert 2*(8*kappa)*(u/2)**4/4 == kappa*u**4/4


def horizon():
    # Check the nonnegative difference in the differential inequality.
    for r, m, v2, n2, field2, radiation in product((4,7), (0,6), (0,1), (0,3), (0,F(1,75)), (0,F(1,200))):
        j = F(angular,r**2)*field2
        rho = Z*(v2+j+mu**2*field2)+radiation
        pressure = Z*(v2-j/3-mu**2*field2)+radiation*F(1,3)
        normal = (v2+n2-j)/2
        sigma = T+rho
        energy = F(m,r**4)+2*T*rho+rho**2
        derivative = -F(4*m,r**4)-6*sigma*(rho+pressure)-4*normal
        gap = F(4*m,r**4)+2*(v2+n2)+12*Z*sigma*v2+4*Z*rho*j+8*sigma*radiation
        assert 2*(1-2*T*Z)*j - derivative == gap >= 0
        assert j <= angular*energy/(2*T*Z*(mu**2*r**2+angular))
    exponent = 1/(2*T*Z)-1
    assert exponent == F(71,9) < 8
    ceiling = F(27,1000)*(1+F(angular,16*mu**2))**8
    y = F(449,1000)
    assert y*y*(F(17,64)+ceiling) < F(1,16)
    assert y+y**3/6+3*y**5/40 > F(465,1000)
    z = F(51,100)
    assert (z-z**3/6)**2 > F(4,17)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    print('Gate integrals', *gate())
    power()
    horizon()
    print('Reciprocal power, angular bound and horizon checks passed.')
