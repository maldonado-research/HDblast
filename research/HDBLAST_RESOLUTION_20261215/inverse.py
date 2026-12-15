"""Check constants for the energy-spectrum inversion and binary tests."""

from fractions import Fraction
from math import comb

from mpmath import iv

iv.dps = 50
F = iv.mpf


def show(key, x):
    print(key, float(x.a), float(x.b))


def threshold():
    """Hann transform floor, channel correction and Volterra norm."""
    a, b = F('0.005'), F('0.835')
    m, q = F('0.84'), 8
    v, pi = iv.sqrt(F('0.9996')), iv.pi
    u0, u1 = iv.sqrt(2*a/m), iv.sqrt(2*b/m)
    D = 1 + F([a, b])
    Y = iv.sqrt(2*m*D)*(2*D/3 + v)/(2*pi)
    Z = iv.sqrt(2*m*(4-D))*(D + v + (4-D)/3)/(2*pi)
    contraction = F('1e-8')*q*q*(Y+Z)/(4*u0)
    assert contraction < F('2e-5')
    bound = F('2e-5')
    eps = bound/(2*(1-bound))
    assert eps < F('1.01e-5')
    z = F('1.6')
    assert q*iv.sqrt(2*m*b)/2 < pi + z
    floor = pi**2*iv.sin(z)/(2*z*(pi+z)*(2*pi+z))
    assert floor > F('0.08')
    diag = (1+a+v)*iv.sqrt(m/2)*q*q*(F('.08')-eps)**2/(pi*u1)
    assert diag > F('0.12')
    second = 2*m*q*q*(F(1)/12 - 1/(2*pi**2))
    coefficient = (1/(1+a+v)+second)*(F('.5')+eps)**2/2
    integral = F(0)
    for i in range(1, 65):
        y = a + (b-a)*i/64
        t = q*iv.sqrt(2*m*y)/2
        w = iv.sin(t)/(2*t*(1-(t/pi)**2))
        assert w > F('.08')
        integral += (b-a)*coefficient/(64*(w-eps)**2)
    assert integral < F('15.2')
    assert iv.exp(F('15.2'))/F('.12') < F('3.4e7')
    show("diagonal lower bound", diag)
    show("integrated Volterra majorant upper bound", integral)


def modulation():
    """Exact Bernstein check of 1 + 28.28*x^2 ± 80*H(x) on 16 cells."""
    Q = Fraction
    lowest = Q(1)
    n = 16
    for C in (Q('1.1644'), Q('1.1646')):
        for sign in (80, -80):
            p = [Q(1), sign*(5*C/33-Q(1, 3)), Q('28.28'), Q(sign), Q(0), -sign*C]
            for k in range(n):
                # Substitute x=(k+t)/n, then convert powers to Bernstein basis.
                poly = [sum(p[j]*comb(j, i)*k**(j-i)/n**j for j in range(i, 6))
                        for i in range(6)]
                bern = [sum(poly[i]*comb(j, i)/comb(5, i) for i in range(j+1))
                        for j in range(6)]
                lowest = min(lowest, *bern)
    assert lowest == Q(18791, 9011200) and lowest > 0
    print("minimum Bernstein coefficient", lowest)


def samples():
    """Use the timing study's outward-rounded sign and conversion bounds."""
    gap = 1-iv.sqrt(F('0.9996'))
    lo, hi = F('3.22e-9')/gap, F('3.55e-9')/gap
    assert lo > F('1.609e-5') and hi < F('1.775e-5')
    alpha, B = F('.05'), F('1.835')
    target = 4*alpha*(1-alpha)

    def needed(affinity):
        return iv.log(target)/(2*iv.log(affinity))

    exact = iv.sqrt(F(15)/16)
    parent = 1-F('6.530e-8')*(1-exact)
    one_bit = (iv.sqrt(1-hi**2)+iv.sqrt((B-1)**2-hi**2))/B
    sufficient = B**2*iv.log(1/alpha)/(2*F('1.609e-5')**2)
    assert needed(exact) > 25
    assert needed(parent) > F('4e8')
    assert needed(one_bit) > F('4.4e9')
    assert sufficient < F('1.95e10')
    show("necessary, full energy per conversion", needed(exact))
    show("necessary, recording nonconversions per incident parent", needed(parent))
    show("necessary, universal binary readout per conversion", needed(one_bit))
    show("sufficient, universal binary readout per conversion", sufficient)


if __name__ == "__main__":
    threshold()
    modulation()
    samples()
