"""Cooling budget for a continuum of passive ports. Integrate in cutoff frequency."""
from math import exp, expm1, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.optimize import root
from scipy.special import roots_legendre

model = run_path(str(Path(__file__).with_name("cone.py")))
integrate, ratio, rule = (model[s] for s in ("integrate", "ratio", "rule"))
fstar, scale, delta = (model[s] for s in ("F_STAR", "COEFF", "DELTA"))
duration = .65 - .5049094070254845
e = 1.8
g = 3*sqrt(1+e*e)/e - e/sqrt(1+e*e)
sigma = (g - sqrt(g*g - 32*fstar))/16
q = sigma - g/(8 + (g/sigma - 8)*exp(duration*g))
V = .03957850769/2
L = q + V
Aend = (1-L/sigma)**2.5


def solve(n):
    nodes = rule(n)
    t, w = roots_legendre(n)

    def moments(x, h):
        # x is the normal-incidence cutoff. At each lower frequency
        # the angular threshold is (ratio(frequency)/r - 1)/h.
        r = ratio(x)
        f, s, d = integrate((x, 1/(r*h)), 0., nodes)
        d += delta*f  # cone.py returns the centered deficit
        H = s/r - f - h*d
        return H, r, f, s, d

    def integrals(params):
        x0, x1, h = params
        H0, r0, *_ = moments(x0, h)
        H1, r1, *_ = moments(x1, h)
        totals = np.zeros(5)
        for m, weight in zip(t, w, strict=True):
            x = x0 + (x1-x0)*(m+1)/2
            H, r, f, s, d = moments(x, h)
            z = (H0/H)**.4  # U / Sigma_star
            dr = ((r-1)*(x/(-expm1(-x))-1)-1)/x
            jac = -.4*sigma*z*s*dr/(H*r*r)
            assert jac > 0 and 0 < f < s and 0 < d < f
            totals += weight*jac*np.array([1, f/s, d/s, 1/(z**2.5*s), 1/(r*H0)])
        totals *= (x1-x0)/2
        return H0, r0, r1, H1*Aend/H0-1, *totals

    def errors(params):
        _, _, _, end, _, power, loss, *_ = integrals(params)
        return end, power/q-1, loss/(delta*q)-1

    fit = root(errors, (1.8, 2.5, 16.), tol=1e-11)
    H0, r0, r1, end, length, power, loss, time, pint = integrals(fit.x)
    x0, x1, h = fit.x
    a, b = (1+delta*h)/H0, h/H0
    p0, p1 = 1/(r0*H0), 1/(r1*H0)
    bound = time/(scale*fstar*duration)
    dual = pint - a*q
    assert 0 < x0 < x1 < 3 and h > 0 and b > 0 and 0 < p0 < p1 < a
    err = max(abs(v) for v in (end, length/L-1, power/q-1,
                                loss/(delta*q)-1, dual/time-1))
    assert err < 1e-10 and 8022 < bound < 8023
    print("Quadrature order and maximum relative residual", n, err)
    out = [x0, x1, h, a, b, p0, p1, time, dual, bound]
    for x, factor in ((x0, 1.), (x1, Aend)):
        _, _, f, s, d = moments(x, h)
        out.extend([s/f, d/f, f*factor*scale*bound])
    assert out[11] < delta < out[14]
    return np.array(out)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lo, hi = solve(16), solve(32)
    change = max(abs(lo/hi-1))
    assert change < 1e-10
    print("Maximum relative change", change)
    print("x0, x1, h, a, b, p0, p1, time, dual, epsilon X^2")
    print(*(f"{v:.13g}" for v in hi[:10]))
    print("S/F, M/F, J/J* at the endpoints")
    for row in (hi[10:13], hi[13:]):
        print(*(f"{v:.13g}" for v in row))
    # Diagnostic only. These radial currents are absent from the relaxation.
    final = sigma - q
    lapse = sqrt(1+e*e) - 2*e*final
    J = final*(g-8*final) - 6*lapse*V/e
    assert .194 < J/fstar < .195
    print("Radial J/J* at the same final state", J/fstar)
