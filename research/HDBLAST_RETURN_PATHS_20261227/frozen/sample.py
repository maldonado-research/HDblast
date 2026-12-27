"""Numerical cross-check of the changing inverse at six representative carriers.

Run with python3 -IB sample.py. Requires NumPy. All times use the source clock.
"""
from math import ceil, pi, sqrt

import numpy as np
from numpy.polynomial import chebyshev as cheb

if not __debug__:
    raise SystemExit("Run with assertions enabled")

END, LAG, LAMBDA = .10001, 2e-10, .9999
REF, INNER = .10278215, 1e-8
A = sqrt(1+1.8**2)
G = 3*A/1.8-1.8/A
S0 = (A-sqrt(A*A-8/1.8**2))/3.6
I4 = 24*np.sum(np.arange(1, 100_001, dtype=float)**(-5))


def source(s):
    age = np.minimum(.1, s)
    ramp = np.sin(5*pi*age)
    xi = age/2 - np.sin(10*pi*age)/(20*pi) + (s-age)
    sigma = G/(8 + (G/S0-8)*np.exp(G*xi))
    gross = sigma*(G-8*sigma)
    width = 1.01*gross/(800*(sigma/REF)**2.5)
    theta = 1e6*np.sqrt(sigma/REF*(.997-.24*(1-ramp*ramp)))
    return ramp, np.sqrt(gross/(2*width)), width, theta


Q = INNER+.625*source(END)[2]


def taper(width):
    # This one direction stays inside the beam throughout the sample.
    position = (Q-INNER)/width
    v = np.full_like(position, .5)
    for _ in range(6):
        a, b = np.cbrt(v), np.cbrt(1-v)
        v -= (v+(a+1-b)/8-position)/(1+(a**(-2)+b**(-2))/24)
    assert np.all((v > .45) & (v < .65))
    a, b = np.cbrt(v), np.cbrt(1-v)
    assert np.max(abs(v+(a+1-b)/8-position)) < 1e-14
    return 1/np.sqrt(1+(a**(-2)+b**(-2))/24)


def thermal(branch):
    scale = 1.8*Q**(1/3)
    n = np.arange(2, ceil(22_560_000*scale)+2, dtype=float)
    omega = np.sqrt(n*n-1)/scale
    keep = ((omega >= 680_000) & (omega <= 22_560_000)
            & ((omega // 80_000) % 2 == branch))
    n, omega = n[keep], omega[keep]
    assert n.size == (624_838, 627_129)[branch]
    weight = (n*omega)**2

    def norm(t):
        return sqrt(np.sum(weight/np.expm1(omega/t)))

    # Interpolate only the normalization. Compare with independent full sums.
    mid, half = 1_310_000, 110_000

    def values(x):
        return np.array([norm(mid+half*w) for w in x])

    coeff = cheb.chebinterpolate(values, 16)

    def fit(theta):
        x = (theta-mid)/half
        assert np.max(abs(x)) <= 1
        return cheb.chebval(x, coeff)

    temperatures = np.r_[np.linspace(mid-half, mid+half, 11), source(END)[3]]
    discrepancy = max(abs(fit(t)/norm(t)-1) for t in temperatures)
    assert discrepancy < 2e-12
    selected = [0, n.size//10, -1]
    print("Branch", branch, "modes", n.size, "normalization error", discrepancy)
    return n[selected], omega[selected], fit


def integrate(n, omega, fit, T, steps):
    # Include the end of the ramp and the delayed sampling time exactly.
    s = np.r_[np.linspace(0, .1, steps+1),
              np.linspace(.1, END-LAG, steps//1024+1)[1:], END]
    ramp, K, width, theta = source(s)
    norm = K[:, None]*(n*omega)/np.sqrt(np.expm1(omega/theta[:, None]))
    norm /= fit(theta)[:, None]
    y = (ramp*taper(width))[:, None]*norm
    gamma = 2.5/T
    a = gamma+1j*(omega-1000)
    z = np.diff(s)[:, None]*a
    step = np.exp(-z)
    mean = -np.expm1(-z)/z
    piece = gamma/a*((1-mean)*y[1:]+(mean-step)*y[:-1])
    # Propagate contributions directly to the penultimate endpoint.
    h0 = np.sum(np.exp(-(END-LAG-s[1:-1, None])*a)*piece[:-1], axis=0)
    h = np.stack((h0, step[-1]*h0+piece[-1]))

    # Reconstruct the physical ports before rotation, then invert the mixer.
    u, c, d = 1/sqrt(5), 11/(5*sqrt(5)), 2/(5*sqrt(5))
    x = (y[-2:]-.8*h)/d
    first, second = x-u*h, -2*u*h
    sent, ret = -d*first+c*second, c*first+d*second
    assert np.max(abs(sent/y[-2:]+1)) < 2e-14
    arrival = LAMBDA*np.exp(-1j*omega*LAG)*ret[0]
    p = (x[1]-c*arrival)/d
    unused = -c*p+d*arrival
    inverse = y[-1]+2.5*h[1]+5.5*(ret[1]-arrival)
    assert np.max(abs(inverse/p-1)) < 3e-14

    pole_rate = 2*np.real(np.conj(h[1])*(u*x[1]-h[1]/2))
    line_rate = abs(ret[1])**2-abs(ret[0])**2
    ledger = (abs(p)**2-abs(y[-1])**2-abs(unused)**2
              -(1-LAMBDA**2)*abs(ret[0])**2)
    residual = np.max(abs(ledger-pole_rate-line_rate)/abs(y[-1])**2)
    assert residual < 1e-13
    power = (800*(theta[-1]/1e6)**5/I4
             * (1.8*theta[-1]*Q**(1/3))**(-3)
             * (n*omega/theta[-1])**2/np.expm1(omega/theta[-1]))
    return np.stack((abs(h[1])/norm[-1], abs(p/norm[-1])**2,
                     abs(p)**2/power)), residual


def run():
    print("Direction", Q, "age", END)
    for branch in (0, 1):
        n, omega, fit = thermal(branch)
        prev = None
        for m in (2048, 4096, 8192, 16384):
            out, residual = integrate(n, omega, fit, (branch+1)*.00016, m)
            change = np.max(abs(out-prev)) if prev is not None else None
            print("steps", m, "energy residual", residual, "change", change)
            prev = out
        assert change < 1e-8
        assert np.max(out[0]) < .028 and np.max(out[2]) < .995
        print("n, omega, |h|/N, |p|^2/N^2, |p|^2/P")
        for j in range(n.size):
            print(int(n[j]), "%.6f" % omega[j], *("%.10g" % x for x in out[:, j]))


if __name__ == "__main__":
    run()
