"""Signed collision rates in the partially resolved HDblast model.

Run python3 -I -B leakage.py with NumPy. The checks use Gamma / tr(Gamma)
so they are independent of the positive overall width. Numerical comparisons
are regression checks. See leakage.md for the exact inequalities.
"""
from fractions import Fraction as F
from math import sqrt

import numpy as np


def block(b, delta, p, mu=0.01):
    """Return the grid, normalized amplitude, energy and pairwise differences."""
    x = np.linspace(-0.5, 0.5, b)
    r = 1.0 + delta*x
    h = np.hypot(p, mu*r)
    v = r/np.sqrt(h)
    v /= np.linalg.norm(v)
    # Evaluate h_i-h_j without subtracting two almost equal energies.
    dh = (mu**2*delta*(x[:, None]-x)*(r[:, None]+r)
          / (h[:, None]+h))
    return x, v, h, dh


def residual(v, phase, window):
    """Return Gamma / G - vv* for a centered law of unit variance."""
    if window == 'Gaussian':
        diff = np.expm1(-phase**2/2)
    elif window == 'asymmetric':
        # Probabilities 4/5 and 1/5 at times -1/2 and 2.
        diff = (4*np.expm1(-0.5j*phase)+np.expm1(2j*phase))/5
    else:
        raise ValueError(window)
    return np.outer(v, v)*diff


def extrema(v, correction):
    """Use Q vv* = 0 before diagonalization for accuracy at small spread."""
    Q = np.eye(len(v))-np.outer(v, v)
    A = Q @ correction
    B = (A+A.conj().T)/2
    lam, vectors = np.linalg.eigh(B)
    d = np.trace(A).real
    ell = max(-lam[0], 0.0)
    return Q, d, ell, lam, vectors


def check_block(b, delta, p, theta, window):
    x, v, h, dh = block(b, delta, p)
    R = dh[-1, 0]
    T = theta/R
    correction = residual(v, T*dh, window)
    gamma = np.outer(v, v)+correction
    Q, d, ell, lam, vectors = extrema(v, correction)
    tol = 5e-13
    assert np.linalg.eigvalsh(gamma)[0] > -tol
    assert lam[1] >= -tol
    assert abs(np.maximum(lam, 0).sum()-d-ell) < tol
    u = Q @ correction @ v
    D = Q @ correction @ Q
    assert ell <= np.linalg.norm(u)/2+tol
    if ell > 1e-7:
        lhs = np.vdot(u, np.linalg.solve(D+ell*np.eye(b), u)).real
        assert abs(lhs-4*ell) < 1e-11

    # The two spectral projectors attain the claimed extrema. Evaluate the
    # original gain and loss law here independently of the residual identity.
    for s, target in ((lam > 0, -d-ell), (lam < 0, ell)):
        occ = vectors[:, s] @ vectors[:, s].conj().T
        assert np.linalg.norm(occ @ occ-occ) < tol
        for f in (0.0, 0.37, 1.0):
            collision = f*gamma-(gamma@occ+occ@gamma)/2
            assert abs(np.trace(Q @ collision)-(target+f*d)) < tol

    # Single dark direction, generally different from the whole dark sector.
    w = Q @ np.exp(1j*x)
    w /= np.linalg.norm(w)
    gw = gamma @ w
    dw = np.vdot(w, gw).real
    seg = np.linalg.eigvalsh((np.outer(w, gw.conj())+np.outer(gw, w.conj()))/2)
    assert abs(seg[-1]-(dw+np.linalg.norm(gw))/2) < tol
    assert abs(seg[0]-(dw-np.linalg.norm(gw))/2) < tol
    sigma = np.linalg.norm(v*(dh @ (v*v)))
    assert abs(h[-1]-h[0]-R) < tol
    assert d <= (T*sigma)**2 + tol
    assert d*d+np.vdot(u, u).real <= (T*T*R*sigma/2)**2+tol
    assert d+ell <= min(1, sqrt(5)*T*T*R*sigma/4)+tol
    assert seg[-1] <= min(1, T*T*R*sigma/2)+tol
    if b in (53, 54) and delta <= 1e-4:
        width = delta*min(0.01, 0.01**2/p if p else np.inf)
        assert d+ell <= 0.165*(T*width)**2+tol


def small_spread(b, delta):
    mu = 0.01
    p = 0.023
    T = 300.0
    x, v, _, dh = block(b, delta, p, mu)
    _, d, ell, _, _ = extrema(v, residual(v, T*dh, 'Gaussian'))
    m2, m4 = np.mean(x**2), np.mean(x**4)
    scale = (T*mu**2*delta/np.hypot(p, mu))**2
    return (d+ell)/scale, m2+np.sqrt(m4-m2**2)/4


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # Rational inequalities for the small-spread constant.
    ratio = (2+F(1, 10**4))/(2-F(1, 10**4))
    assert F(54, 156)*ratio < F(59, 100)**2
    assert 5*F(59, 100)**2 < (8*F(165, 1000))**2

    _, v, _, _ = block(2, 1.2, 0.0)
    gamma = np.diag(v*v)
    _, d, ell, _, _ = extrema(v, gamma-np.outer(v, v))
    assert abs(d-0.32) < 1e-14 and abs(ell-0.04) < 1e-14
    print(f"Two-level f=0 range in units of G   [{-d-ell:.6f}, {ell:.6f}]")

    n = 0
    for b in (2, 3, 53, 54):
        for delta, p in ((1e-6, 0.0), (1e-4, 0.5), (0.1, 0.017), (1.95, 0.001)):
            for theta in (0.02, 0.7, 4.0, 30.0):
                for window in ('Gaussian', 'asymmetric'):
                    check_block(b, delta, p, theta, window)
                    n += 1
    print(f"Finite-window cases checked   {n}")
    for b in (53, 54):
        for delta in (1e-3, 1e-5, 1e-7):
            measured, limit = small_spread(b, delta)
            print(f"b={b} spread {delta:g}   ratio {measured:.10f}   limit {limit:.10f}")
            assert abs(measured-limit) < 2*delta**2+1e-13


if __name__ == '__main__':
    main()
