"""Angular line bounds with an expanding free Dirac parent, plus mode checks."""
from fractions import Fraction as F
from math import factorial

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import roots_legendre


def series(x):
    y = sum(x**j / factorial(j) for j in range(61))
    return y, y + x**61 / factorial(61) / (1 - x/62)


def bounds():
    e, m = F(".5"), F(".01")
    q0, q1 = F(".499899"), F(".499900")
    assert q0**2 < e**2 - m*m < q1**2
    u, a = F("98.064"), F("1.001001")
    assert 2 * (series(F(".0005"))[1] - 1) / (20*F("5.1e-7")) < u
    assert series(F(".001"))[1] < a
    assert (e-q1)/(2*e) >= F(".01")**2
    mixing = m*(a-1)/(2*q0)
    drift = m**2*(a*a - 1)/(2*e)
    assert mixing < F(".0000101") and drift < F(".000000201")
    assert drift * u < F(".000021")
    # Nonstationary phase estimate for the negative-energy amplitude.
    assert q0**2 > 5*m**2*a**2
    ap = 20*F("5.1e-7")*(1+10*F("5.1e-7")*u)
    mx = m*q1*ap/(4*e**3)
    assert mx < F("1.021e-7") and (2+mixing)*mx < F("2.1e-7")
    eps = F(".000043")
    assert F(".000021")+mixing**2/2+F("2.1e-7")/F(".01") < eps
    half = F(".7071067")
    mass = F(".49989")
    assert 2*half**2 < 1 and ((half-eps)/(1+eps))**2 > mass
    w = 2*F("3.14159")*mass/u
    assert q0 + w/2 > F(".5159")
    y = F(".000600072")
    assert 4*y/(q0*w) < F(".15")
    assert 2*y**2/(q0*w) < F(".000045")
    batch = 2 * F(".000663201231") * F(".001")**2
    assert 40 * F("1.478") * batch / 12 * 2/(w*q0**2) < F(".000002")
    assert 1+2*q1/w < series(F("3.48"))[0]
    assert (e+q0)/(e-q0) > series(F("9.19"))[1]
    assert F("4.48") < F(".488")*F("9.19")
    assert (e-q0)*u < F(".01")
    assert 1-F(".01")**2/2 > eps
    print("Mixing, phase drift, line mass lower bound, width lower bound",
          *map(float, (mixing, drift*u, mass, w)))


E, M, G = .5, .01, 5.1e-7
Q = np.sqrt(E*E-M*M)
U = 2*np.expm1(.0005)/(20*G)


def a(u):
    return (1+10*G*u)**2


def angle(u):
    return .5*np.arctan(M*a(u)/Q)


def rotate(t, y):
    c, s = np.cos(t), np.sin(t)
    return np.array([c*y[0] - s*y[1], s*y[0] + c*y[1]])


def mode(method, t, tol):
    def rhs(u, y):
        left, right = y
        m = M*a(u)
        if method == "physical":
            return -1j*np.array([Q*left + m*right, m*left - Q*right])
        base = np.hypot(Q, m)
        rate = 10*G*Q*M*(1+10*G*u)/(base*base)
        return np.array([-1j*base*left + rate*right, 1j*base*right - rate*left])

    initial = np.array([1+0j, 0j])
    if method == "physical":
        initial = rotate(angle(0), initial)
    sol = solve_ivp(rhs, (0., U), initial, t_eval=t, method="DOP853",
                    rtol=tol, atol=tol*1e-3)
    assert sol.success
    result = sol.y if method == "physical" else rotate(angle(t), sol.y)
    assert np.abs((np.abs(result)**2).sum(axis=0)-1).max() < 1e-9
    return result


def test(order, tol):
    x, w = roots_legendre(order)
    t = (x+1)*U/2
    state = mode("physical", t, tol)
    diff = np.abs(state - mode("basis", t, tol)).max()
    ref = np.sin(angle(t))
    amp = np.exp(1j*E*t)*state[1]
    err = np.max(np.abs(amp/ref - 1))
    assert diff < 1e-9 and err < .000043
    pulse = np.sin(np.pi*t/U)**2
    weight = w*pulse**2
    norm = weight @ np.abs(amp)**2
    # Parseval. Compare scalar functions with the norms of both retained.
    ratio = np.sqrt((weight @ np.abs(amp-ref)**2)/(weight @ ref**2))
    threshold = np.abs((w*pulse*np.exp(1j*(Q-E)*t)) @ amp)**2
    density = (U/2)*threshold/(2*np.pi*norm)
    print("Nodes, basis difference, sampled maximum fractional error, "
          "relative L2 error, line density at threshold",
          order, diff, err, ratio, density)
    return ratio, density


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    bounds()
    lo = test(384, 2e-12)
    hi = test(768, 8e-14)
    np.testing.assert_allclose(lo, hi, rtol=1e-5, atol=1e-12)
