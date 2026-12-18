"""Rational checks for tensor.md. Run python3 -I -B tensor.py.

The pointwise tests sample the product rules on arbitrary local field data.
The gain check uses inequalities on the full stated interval.
"""
from dataclasses import dataclass
from fractions import Fraction as Q


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


e = Q(9, 5)


@dataclass(frozen=True)
class Jet:
    """A value and its first u and r derivatives at one event."""
    value: Q
    du: Q = Q(0)
    dr: Q = Q(0)

    def __add__(self, other):
        if not isinstance(other, Jet):
            other = Jet(Q(other))
        return Jet(self.value + other.value, self.du + other.du, self.dr + other.dr)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Jet):
            other = Jet(Q(other))
        return Jet(self.value * other.value,
                   self.du * other.value + self.value * other.du,
                   self.dr * other.value + self.value * other.dr)

    __rmul__ = __mul__

    def __sub__(self, other):
        return self + other * (-1)

    def __pow__(self, power):
        factor = power * self.value**(power-1)
        return Jet(self.value**power, factor * self.du, factor * self.dr)


def pointwise(ell, r0, mass, power, C0, dC, data):
    """Differentiate both currents, including the off-shell wave residual."""
    lam = ell * (ell+2)
    h0, hu0, hr0, hur, hrr = data
    r = Jet(r0, dr=Q(1))
    C = Jet(C0, du=dC)
    f = 1 + r**2 - Jet(mass, du=-power)*r**(-2)
    h = Jet(h0, hu0, hr0)
    hu, hr = Jet(hu0, dr=hur), Jet(hr0, du=hur, dr=hrr)
    residual = (r**3*hr).du + (r**3*(hu-f*hr)).dr + lam*r0*h0
    E = Q(1, 2)*(r**3*f*hr**2 + lam*r*h**2)
    F = r**3*hu*(hu-f*hr)
    check(E.du + F.dr - hu0*residual == r0**3*f.du*hr0**2/2, 'ordinary current')

    X = e*r**(-1)
    Z = X*C*(r-e)
    Er = Q(1, 2)*r**3*(X*f+2*Z)*hr**2
    Ea = Q(1, 2)*X*lam*r*h**2
    flux = X*F + Q(1, 2)*Z*(lam*r*h**2-r**3*f*hr**2)
    lhs = (Er+Ea).du + flux.dr - (X*hu+Z*hr).value*residual
    rho = 1-e/r0
    drift = C0*(r0-e)
    omega = 2*drift/(f.value+2*drift)
    G1 = f.du/(C0*f.value)-1+rho+f.value/(2*C0*r0)
    G2 = dC/C0**2+f.dr/(2*C0)+9*rho/4
    G = (1-omega)*G1+omega*G2
    square = X.value*r0**2*(hu0-(f.value-3*drift)*hr0/2)**2
    check(lhs == C0*(Ea.value+G*Er.value)-square, 'weighted current')

    diff = hr0-ell*h0/r0
    check(r0**3*hr0**2+lam*r0*h0**2 ==
          r0**3*diff**2 + (ell*r**2*h**2).dr, 'core trace')
    check(r0**2*hr0**2+lam*h0**2 ==
          r0**2*diff**2 + ell*h0**2 + (ell*r*h**2).dr, 'gap trace')


def wall(ell, a, h, hdot, beta, v):
    lam = ell*(ell+2)
    L = beta+v
    f = beta**2-v**2
    hu, hr = beta*hdot, hdot/L
    E = (a**3*f*hr**2+lam*a*h**2)/2
    F = a**3*hu*(hu-f*hr)
    adot = v*L  # da/du
    X = e/a
    Z = X*adot
    Estar = X*E+Z*a**3*hr**2
    Fstar = X*F+Z*(lam*a*h**2-a**3*f*hr**2)/2
    check(adot*E-F == a**3*adot*(lam*h**2/a**2-hdot**2)/2, 'wall work')
    check(adot*Estar == Fstar, 'wall cancellation')


def gain():
    """Check margins using the cited launch, cap and expansion bounds."""
    a0, af = Q('2.46'), Q(6)
    low, high = Q('.735'), Q('.955')
    f0 = 1+e*e-8/e**2
    check(f0 > 1 and f0/(1+e*e) > Q('.64')**2, 'core weight')
    check(Q(17, 64)-a0**(-2)+8*a0**(-4) < Q('.565')**2, 'free start')
    check(Q('.463')*Q('1.588') > low, 'lower Hx')
    check(Q('.565')*(Q(9, 8)+Q('.565')) < high, 'upper Hx')
    check(4*e*low > Q('5.29'), 'lower C')
    check(max(a*a/(a-e) for a in (a0, af))*high < 9, 'upper C')
    check((1/low+Q('.463')**(-2))/(8*Q('4.88')) < Q('.16'), 'Hx derivative')
    check(13/(Q('5.29')*e**2*f0) < Q('.43'), 'power term')
    check((1+af**(-2))*(1-e/af) < low, 'angular coefficient')
    check(max((e+8/e**3)/a0, 1+8/a0**4) < Q('1.76')*low, 'radial derivative')
    # r^2 ((r-3.6)^2+1) above 8, using r(3.6-r) decreasing up to r=3.
    for lo, hi in ((e, Q('2.6')), (Q('2.6'), Q(3))):
        check((hi*(2*e-hi))**2+lo**2 > 8, 'lower bound on f')
    check(18/(18+Q('7.2')) == Q(5, 7), 'weight')
    check(Q('2.16')+Q('1.76')+Q(9, 4) == Q('6.17'), 'second coefficient')
    # Affine comparisons attain their extrema at the endpoints of each piece.
    ac = Q('2.85')
    check(19*(1-e/ac)-3 == 4, 'crossing')
    for a in (a0, ac, af):
        t = 1-e/a
        for omega in (Q(0), Q(5, 7)):
            g = (1-omega)*(t-Q('.07')) + omega*(Q('6.17')*t-1)
            check(g <= max(1, (19*t-3)/4), 'growth envelope')
    fourth = ((ac-e)/(a0-e))**4*(af/ac)**19*((ac-e)/(af-e))**3
    check(fourth < 20**4, 'integrated gain')
    check(40/(Q('.64')*e*af) < Q('5.8'), 'receiver amplitude')


if __name__ == '__main__':
    cases = 0
    for ell in (2, 7, 1024):
        for r in (e, Q('2.46'), Q(4), Q(6)):
            for data in ((1, -2, 3, -4, 5), (0, 3, -5, 1, 0), (2, 0, 0, 1, 2)):
                pointwise(ell, r, Q(8), Q(9), Q(7), Q(-4), tuple(map(Q, data)))
                pointwise(ell, r, Q(5), Q(0), Q(11, 2), Q(7), tuple(map(Q, data)))
                cases += 2
        for h, hd in ((1, 0), (0, 1), (-2, 3)):
            wall(ell, Q(4), Q(h), Q(hd), Q(9, 2), Q(2))
    print(cases, 'local current and trace tests, 9 wall tests passed')
    gain()
    print('Energy gain below 20 and final squared amplitude bound 5.8/ell verified')
