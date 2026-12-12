"""Check the linear current, continuum comparison and cutoff bounds in linear.md."""
from fractions import Fraction as Q
from math import asinh, hypot, isqrt, log, pi, sqrt
import json

import numpy as np
from scipy.integrate import quad


CHARGE = .303
C = CHARGE**2/(2*pi**2)
L = 50.e-6/1.973269804e-16
OMEGA = sqrt(CHARGE * sqrt(6)*2.435e18/L * sqrt(2.e-25))
MU = .000511/OMEGA
# radius, upper bound on absolute response error, upper bound on relative error
TABLE = ((4, "3.957e-6", ".006364"),
         (8, "9.910e-7", ".001597"),
         (12, "4.406e-7", ".000711"),
         (16, "2.479e-7", ".000400"),
         (24, "1.102e-7", ".000178"),
         (32, "6.197e-8", ".000100"),
         (64, "1.550e-8", ".000025"))


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def certify_limits():
    """Prove the two rounded error columns using only fractions and integer roots."""
    m_hi = Q(".28611891")
    length = Q("50e-6")/Q("1.973269804e-16")
    charge = Q(".303")
    mu4 = Q(".000511")**4 * length**2 / (
        charge**2 * 6 * Q("2.435e18")**2 * Q("2e-25"))
    need(0 < mu4 < m_hi**4, "mass interval")
    c_hi = charge**2 / (2*Q("3.1415926")**2)
    for radius, absolute, relative in TABLE:
        squared = radius**2/(radius**2 + m_hi**2)
        scale = 10**15
        v = Q(isqrt(int(squared*scale**2)), scale)
        need(0 < v and v*v <= squared < 1, "velocity enclosure")
        need(c_hi/2*((1-v)-(1-v**3)/9) < Q(absolute), "absolute cutoff error")
        need(1-(5*v**3-v**5)/4 < Q(relative), "relative cutoff error")


def kappa(radius):
    """Slow coefficient for the sphere centered at the reference potential."""
    v = radius/hypot(radius, MU)
    return C/3*(asinh(radius/MU)-v+v**3/6)


def integrate(fun, upper=1.):
    return quad(fun, 0., upper, epsabs=3e-14, epsrel=3e-13, limit=200)[0]


def raw(radius, t):
    """Integrate j/e' directly in momentum using the angular average."""
    def kernel(p):
        w = hypot(p, MU)
        return .5*C*p*p*(MU**2+2*p*p/3)/(w**3*(p*p+MU**2*(1-t)))
    return integrate(kernel, radius)


def matched(vmax, t):
    """Subtracted response in velocity coordinates. t = (frequency/(2*mu))^2."""
    return C*t/2*integrate(lambda v: v*v*(1-v*v/3)/((1-t)+t*v*v), vmax)


def covariant(t):
    """Feynman parameter integral, folded and mapped by v=|2x-1|."""
    return -C/4*integrate(lambda v: (1-v*v)*log((1-t)+t*v*v))


def check_spin():
    """Solve the Cartesian linearized Bloch equation for unit potential amplitude."""
    max_error = 0.
    for k, u in ((0., 0.), (.7, .1), (-.4, .9), (2., .5)):
        rho = hypot(MU, u)
        w = hypot(k, rho)
        cross = np.array([[0.,-k,0.], [k,0.,-rho], [0.,rho,0.]])
        for fraction in (.2, .65, .93):
            zeta = 2*MU*fraction
            rhs = np.array([0., -2*rho/w, 0.])
            dR = np.linalg.solve(-1j*zeta*np.eye(3) - 2*cross, rhs)
            j = dR[2] + rho**2/w**3
            expected = -zeta**2 * rho**2/(w**3*(4*w*w-zeta**2))
            max_error = max(max_error, abs(j-expected))
    need(max_error < 1e-12, "Cartesian spin response")
    return float(max_error)


def prove():
    certify_limits()
    spin_error = check_spin()
    worst = 0.
    rows = []
    for radius, absolute, relative in TABLE:
        v = radius/hypot(radius,MU)
        slow = kappa(radius)
        need(0 < slow < 1, "field coefficient")
        worst = max(worst,abs(raw(radius,0.)-slow))
        a = (MU/radius)**2
        for t in (.01, .25, .50, .9, .999, 1.):
            finite, infinite = matched(v,t), matched(1.,t)
            worst = max(worst,abs(raw(radius,t)-slow-finite),
                        abs(infinite-covariant(t)))
            error = infinite-finite
            leading = C*t*a/6
            first = leading*(1-(1-t/2)*a)
            need(0 < error < float(absolute) and error/infinite < float(relative),
                 "sampled cutoff bounds")
            need(first-2e-17 < error < first + leading*7*a*a/8 + 2e-17,
                 "two-term estimate")
        rows.append(dict(radius=radius, kappa=slow, Z=1-slow,
                         absolute_below=float(absolute), relative_below=float(relative)))
    need(worst < 1e-12, "radial and covariant response")
    return dict(mu=MU, spin_error=spin_error, integral_error=worst, cutoffs=rows)


if __name__ == "__main__":
    print(json.dumps(prove(), indent=2, allow_nan=False))
