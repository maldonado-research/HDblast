"""Independent double-null check using Heun integration and a shifted shear.

Requires Python 3.10+ and NumPy. Run with assertions enabled.
The final two auxiliary return labels are used only for radial derivatives.
"""
from math import atan, exp, sqrt

import numpy as np


e = 1.8
A = sqrt(1 + e**2)
a, c = e / A, A / e
d, g = c - a, 3*c - a
sigma0 = (A - sqrt(A**2 - 8/e**2)) / (2*e)
T = 0.436969434986941768
names = ("X", "E", "M", "P", "q", "theta", "K_TF", "Z", "G", "W_gap")


def source(t):
    sigma = g / (8 + (g/sigma0 - 8)*exp(g*t))
    j = g - 8*sigma
    b = A - 2*e*sigma
    return sigma, j, b, 2*e*sigma*j, e**2*(A**2 - b**2)


def radii(t, x):
    sigma, j, b, db, mu = source(t)
    r = e + b*x
    H = (1 + r*r - mu/(r*r))/(b*b) + 2*db*x/b
    return H, r, sigma, j, b, db, mu


def rays(delta, n):
    """Integrate x_t = -H/2 backwards from x(v,v) = 0 at each return time."""
    x = np.zeros(1)
    rows = [x]
    for i in range(n-1, -1, -1):
        k = radii((i+1)*delta, x)[0]
        pred = x + delta*k/2
        x = np.r_[0., x + delta*(k + radii(i*delta, pred)[0])/4]
        rows.append(x)
    return rows[::-1]


def integral(y, dx):
    """Primitive from the wall at fixed launch time via composite trapezoids."""
    z = np.empty_like(y)
    z[0] = 0
    z[1:] = np.cumsum((y[1:] + y[:-1])*(dx/2))
    return z


def solve(n, ell=2, rate=1., end=T):
    """Unit marker seed and gain. Quiet core, round launch, static source."""
    L = ell*(ell+2)
    lam, D = L/e**2, (L-3)/e**2
    delta = end/n
    assert n >= 32 and end + 2*delta < .5049
    xs = rays(delta, n+2)
    zeta = atan(e) - np.arange(n+3)*delta/(2*A)
    potential = ((L+.75)/np.sin(zeta)**2 - .25/np.cos(zeta)**2)/A**2

    def rhs(i, state, B, F, output=False):
        x = xs[i]
        dx = np.diff(x)
        assert dx.min() > 0
        H, r, sigma, j, b, db, mu = radii(i*delta, x)
        p, s = b/r, db*x/r
        Hx = 2*(r + mu/r**3 + db)/b
        q, theta, kappa, K, nu, y, E = state

        # Use the spatial curvature and the transported marker density
        # to reconstruct the angular metric at the layer.
        psi0 = (c*kappa - E/2)/D
        h0 = (nu + 3*psi0)/L
        h = (e**1.5*h0 + integral(r**1.5*F, dx))/r**1.5
        G = F - 1.5*p*h
        minus = -2/3*(D*e**2*G[0] + kappa + theta + 3*c*K)
        plus = (c*E/2 - B[0])/lam
        M, P = (plus + minus)/2, (plus - minus)/2
        K_tf = -(kappa + 1.5*M)/D
        Z = -(theta + 3*c*K - 1.5*P)/D
        dstate = np.array([
            -2*theta + (8*sigma + j/2)*q - y,
            lam*q/2 + (3*c+a)*kappa - 3*c*y + E,
            -lam*K - d*theta, y - kappa - d*q/2 + M,
            -theta, rate*(nu/4 - y), -lam*P
        ])

        # B = twice the v derivative of the core wave variable.
        field = E + integral(B, delta)/2
        dB = -potential[:len(B)]*field/2

        # F = h_x + 3 p h/2. Its evolution contains no time derivatives
        # on the right. Recover psi's trace contribution analytically.
        trace_x0 = (kappa + theta)/3 + (p[0]/2 - 2*sigma)*q
        psi = (L*h - nu)/3 + trace_x0*e*x/r
        psix = L*G/3 + trace_x0*(e/r)**2
        I = (e**3*(q/2-K) + integral(2*r**3*(psix-G), dx))/r**3
        w = -2*r**2*integral(I/r**2, dx)
        dF = ((Hx/2 - 1.5*s + .75*H*p)*G
              + 1.5*(db*e/r**2 + H*p**2/2)*h
              + (3*p*w - 2*I + psi)/(2*r**2))

        if output:
            g1 = (G[1] - G[0])/x[1]
            g2 = (G[2] - G[0])/x[2]
            gx = (x[2]*g1 - x[1]*g2)/(x[2] - x[1])
            Wgap = -e**2*(gx + 2*p[0]*G[0])
            return np.array([kappa/D, E, M, P, q, theta, K_tf, Z, G[0], Wgap])
        return dstate, dB, dF

    state = np.array([0., 0., 0., 0., 0., 1., 0.])
    B, F = np.zeros(n+3), np.zeros(n+3)
    for i in range(n):
        ds, db, df = rhs(i, state, B, F)
        B, F = B[1:], F[1:]
        db, df = db[1:], df[1:]
        ds2, db2, df2 = rhs(i+1, state + delta*ds, B + delta*db, F + delta*df)
        state += (delta/2)*(ds + ds2)
        B += (delta/2)*(db + db2)
        F += (delta/2)*(df + df2)
    return rhs(n, state, B, F, output=True)


def check():
    """Refine by factors of two and compare with the spectral calculation."""
    # Reference values from evolve.py at n=35, independent of this solver.
    spectral = np.array([
        -.084652640055071, -.0037315271863925, -.012897784216732,
        .01185101956148, .23718118295508, -1.3055437251731, .097189286313734,
        .027304058375871, .038423871817779, -.00155071441444,
    ])
    grids = (512, 1024, 2048, 4096)
    results = np.array([solve(n) for n in grids])
    changes = np.diff(results, axis=0)
    ratios = changes[:-1]/changes[1:]
    assert np.max(abs(ratios - 4)) < .04
    richardson = (4*results[1:] - results[:-1])/3
    assert np.max(abs(richardson[-1] - richardson[-2])) < 1e-10
    print("n", *names)
    for n, row in zip(grids, results):
        print(n, *[f"{value:+.13g}" for value in row])
    print("Refinement ratios", ratios.min(), ratios.max())
    print("Richardson", *[f"{value:+.13g}" for value in richardson[-1]])
    error = max(abs(richardson[-1] - spectral))
    print("Maximum absolute difference from spectral endpoint", error)
    assert error < 1e-10

    def tide(**args):
        return (4*solve(1024, **args)[-1] - solve(512, **args)[-1])/3

    # Two signs on either side of the predicted zero, with a separate
    # integration for each endpoint. This does not establish uniqueness.
    left, right = tide(end=.3327), tide(end=.3328)
    print("W_gap at t = .3327 and .3328", left, right)
    assert 2.4e-7 < left < 2.6e-7 and -4e-7 < right < -3.7e-7
    slow, fast = tide(ell=4, rate=1), tide(ell=4, rate=3)
    print("Degree 4, rates 1 and 3 at the final label", slow, fast)
    assert 4.2e-5 < slow < 4.3e-5 and -4.5e-5 < fast < -4.4e-5

    # Extrapolate W_gap(t)/t^3 to the origin using three short intervals.
    step = .005
    samples = [tide(end=t)/t**3 for t in (step, 2*step, 4*step)]
    leading = (8*samples[0] - 6*samples[1] + samples[2])/3
    predicted = sigma0*(c-2*sigma0)/4
    print("Cubic gap coefficient, extrapolated and analytic", leading, predicted)
    assert abs(leading - predicted) < 3e-6


if __name__ == "__main__":
    check()
