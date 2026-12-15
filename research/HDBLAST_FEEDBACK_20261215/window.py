"""Bounds and one-dimensional quadrature for a finite emission interval."""
from fractions import Fraction as F
from math import expm1, factorial, log, log1p, pi, sin, sqrt

from scipy.integrate import quad
from scipy.special import exp1

E, Q = .5, .5 * sqrt(.9996)
U = 2 * expm1(.001 / 2) / (20 * 5.1e-7)
RATE = 2 * pi / U
SHIFT = (E - Q) / RATE
BETA, BATCH = 1.4773856488888, 2 * .000663201231 * .001**2


def bounds():
    def series(x):
        total = sum(x**j / factorial(j) for j in range(65))
        return total, total + x**65 / factorial(65) / (1 - x/66)

    e, q0, q1 = F(".5"), F(".499899"), F(".499900")
    assert q0**2 < e**2 * F(".9996") < q1**2
    umax = F("98.064")
    assert 2 * (series(F(".0005"))[1] - 1) / (20*F("5.1e-7")) < umax
    width = F("3.14159") / umax
    assert q0 + width/2 > F(".5159")
    assert 1 + 2*q1/width < series(F("3.48"))[0]
    assert (e+q0)/(e-q0) > series(F("9.19"))[1]
    assert F("4.48") < F(".488") * F("9.19")
    y = F(".000600072")
    assert 4*y/(q0*width) < F(".15")
    assert 2*y**2/(q0*width) < F(".000045")
    batch = 2 * F(".000663201231") * F(".001")**2
    assert 40 * F("1.478") * batch / 12 * 2/(width*q0**2) < F(".000002")
    assert (e-q0)*umax < F(".01")
    print("Verified finite-window upper ratio 0.488 and lower mean energy 0.5159")


def shape(y):
    # Line density per unit y = (s-E) U/(2 pi). Stable at y=0,1.
    def sinc(x):
        return 1.0 if x == 0 else sin(pi*x)/(pi*x)
    amp = sinc(1-y)/(y*(1+y)) if y > .5 else sinc(y)/(1-y*y)
    return (2/3) * amp**2


def average(test, panels):
    def integrand(y, gap):
        return shape(y) * (2*Q + gap) / (E+Q) * test(gap)

    def start(x):
        h = (1 + SHIFT) * x**4
        return 4 * (1 + SHIFT) * x**3 * integrand(h - SHIFT, RATE * h)

    amount = quad(start, 0., 1., epsabs=2e-13, epsrel=2e-13)[0]
    for j in range(1, panels):
        amount += quad(lambda y: integrand(y, RATE*(y + SHIFT)), j, j+1,
                       epsabs=2e-13, epsrel=2e-13)[0]
    return amount


def compare(n):
    number = average(lambda d: 1., n)
    energy = average(lambda d: Q+d, n) / number
    inv = average(lambda d: (2/Q)*log1p(2*Q/d), n) / number
    return number, energy, inv, inv / (2/Q * log((E+Q)/(E-Q)))


def diagnostic(number):
    f0 = 2*Q/(E+Q) * shape(-SHIFT) / (RATE * number)
    alpha = 4*f0/Q
    # The lepton marginal at p=Q uses 0 <= d <= 2Q.
    ell = (40*BETA/12) * BATCH / Q**4 / number * quad(
        lambda d: (2*Q-d)*(2*Q+d)/(E+Q)*shape(d/RATE-SHIFT)/RATE,
        0., 2*Q, epsabs=1e-13, epsrel=1e-13)[0]
    coeff = 10*BETA*BATCH*alpha**2*(1-ell/.01)
    print("Threshold density, scalar slope, lepton occupation at Q, log coefficient",
          f0, alpha, ell, coeff)
    assert 0 < ell < 2e-6 and coeff > 0
    # Independently integrate the scalar and partner weight restricted to
    # a small k. The inverse contribution per d log k tends to coeff.
    def product(k):
        marginal = quad(lambda x: 2*k*(2*Q+2*k*x-2*k)/Q**2 *
                         (2*Q+2*k*x)/(E+Q) * shape(2*k*x/RATE-SHIFT)/RATE / number,
                         0., 1., epsabs=1e-22, epsrel=1e-12)[0]
        # Freeze only the continuous partner factor at threshold.
        return 10*BETA*BATCH*(marginal/k)**2*(1-ell/.01)
    assert abs(product(1e-10)/coeff-1) < 1e-7
    # For a uniform depth between 0 and zmax, compare Tonelli's two orders.
    scale = .01
    a = quad(lambda x: exp1(scale*x), 0., 1.)[0]
    b = quad(lambda x: -expm1(-scale/x)/scale, 0., 1.)[0]
    assert abs(a-b) < 1e-9 and abs(a-exp1(scale)+expm1(-scale)/scale) < 1e-9


def main():
    bounds()
    old = compare(64)
    new = compare(256)
    print("Count/local, mean energy, inverse sum, inverse sum/local", *new)
    assert max(abs(a/b - 1) for a, b in zip(old, new, strict=True)) < 1e-7
    assert new[1] > .5159 and new[3] < .488
    diagnostic(new[0])
    return new


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    main()
