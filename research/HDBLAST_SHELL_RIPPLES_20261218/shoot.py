"""Numerical comparison only. Integrate from two finite radial cutoffs.

Use python3 -I -B shoot.py with scipy and numpy. See vacuum.md for conventions.
"""
from math import exp, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

E, MASS = 1.8, 8.0
A, D = sqrt(1+E**2), sqrt(1+E**2-MASS/E**2)
SIGMA = (A-D)/(2*E)
W = (E**2/A+A-D)/(3*D)


def matrix(r, mass, L, P):
    j = mass/r**2
    f = 1+r**2-j
    g = 2*j-1
    C0 = L+3*g
    H = (r**2+j)/f
    R = P*r**2/f
    return (1+3*R-12*j/C0, 1/f-3*(H+3*R)/C0,
            L*(1+R)-4+(3*R-1)*g, -3*(1+R))


def column(mass, ell, s, cutoff):
    L = ell*(ell+2)
    fe = 1+E**2-mass/E**2
    P = s*s*fe/L
    direction = -1 if mass else 1
    ratio = (L-3)*(1+P)/(1+3*P) if mass else ell-1

    def rhs(x, z):
        a, b, c, d = matrix(E*exp(x), mass, L, P)
        # Subtract a scalar multiple of I to control the dynamic range.
        # This rescales the fundamental column by a positive factor only.
        shift = (a+d+direction*sqrt(abs((a-d)**2+4*b*c)))/2
        y, w = z
        return (a-shift)*y+b*w, c*y+(d-shift)*w

    sol = solve_ivp(rhs, (-direction*cutoff, 0), (1, ratio), method='DOP853',
                    atol=2e-12, rtol=2e-11)
    if not sol.success:
        raise ArithmeticError(sol.message)
    y, X = sol.y[:, -1]
    y, X = sol.y[:, -1]/np.hypot(y, X/ell)
    m11, m12, _, _ = matrix(E, mass, L, P)
    c = sqrt(fe)/E
    a = (E+mass/E**3)/sqrt(fe)
    V = X/(E*sqrt(fe))
    phi = -(m11+1)*y+(1/fe-m12)*X
    U = 3*s*s*E**2/L*(V-(a-c)*y)-2*V-(a-c)*phi
    return np.array([phi, y, U, V]), np.array([a, c, 1-3*mass/E**4-a*a, c*(a-c)])


def match(ell, s, slope, cutoff):
    p, kp = column(MASS, ell, s, cutoff)
    m, km = column(0, ell, s, cutoff)
    cols = np.column_stack([p, -m, kp-km])
    return np.array([cols[0], cols[1], cols[2]+(2+3*slope)*cols[3]])


def root(ell, slope, cutoff):
    def det(s):
        return np.linalg.det(match(ell, s, slope, cutoff))
    return brentq(det, 0.5 if ell == 2 else 0.1, max(4, sqrt(ell*(ell+2))/E))


def main():
    print('Sigma, w, sqrt(w), formal offset', SIGMA, W, sqrt(W), -SIGMA*sqrt((1+W)/W))
    print('ell   slope   s   s/k   s-k*sqrt(w)   cutoff difference   relative residual')
    for ell in (2, 3, 4, 6, 10, 20, 40, 80, 160, 320):
        for slope in ((0, 1/3, W, 1) if ell == 2 else (1,)):
            k = sqrt(ell*(ell+2))/E
            s = root(ell, slope, 10)
            change = abs(root(ell, slope, 6)-s)
            B = match(ell, s, slope, 10)
            v = np.linalg.svd(B)[2][-1]
            error = np.linalg.norm(B@v)/np.linalg.norm(B)
            print(ell, f'{slope:.7f} {s:.11f} {s/k:.11f} {s-k*sqrt(W):.11f}',
                  f'{change:.3e} {error:.3e}', flush=True)
            if not (change < 1e-7 and error < 1e-9 and s > 0):
                raise ArithmeticError('Check cutoff convergence or junction conditions')


if __name__ == '__main__':
    main()
