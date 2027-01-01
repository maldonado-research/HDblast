"""Independent time-domain check of the late displacement variance.

Run python3 -IB projection_check.py beside transfer.py. Integrate the terminal
response backwards. Contract it against the free bath correlation in elapsed
time, using exponential integrals at zero temperature and thermal poles at
positive temperature. The comparison uses only the public results function.
"""
from math import exp, log, pi, tan
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import digamma, expi, roots_legendre

sys.path.insert(0, str(Path(__file__).resolve().parent))
from transfer import results

H, TAU, T = 0.282, 0.00343, 72.
H0 = 1.5
K = 1 / (H * TAU)
L = K - H0
G = (10.0 + 0.05) / H


def cosine_transform(z):
    """Integral of t cos(zt)/(1+t^2) on the positive half-line, z > 0."""
    if z > 400:
        w = 1 / z**2
        return -w * (1 + 6*w + 120*w**2 + 5040*w**3)
    return -0.5 * (exp(-z) * expi(z) + exp(z) * expi(-z))


def correlations(lags, count):
    """Rows are vacuum and thermal symmetrized correlations of free B."""
    # Partial fractions give the difference of the h and lambda transforms.
    vacuum = np.array([
        cosine_transform(H0 * r) - cosine_transform(L * r)
        if r else log(L / H0) for r in lags
    ])
    # Residues at i*h, i*lambda and the Matsubara frequencies i*2*pi*n*T.
    # The chosen temperature has no coincident poles.
    a, b = H0 / (2*pi*T), L / (2*pi*T)
    n = np.arange(1., count + 1)
    weights = n / (n*n - a*a) - n / (n*n - b*b)
    thermal = np.empty_like(lags)
    for j, r in enumerate(lags):
        if r == 0:
            thermal[j] = digamma(b) - digamma(a) + 0.5 * (1/b - 1/a)
        else:
            # Omit individual exponentials below exp(-50).
            m = min(count, int(50 / (2*pi*T*r)))
            thermal[j] = (pi/2 * (exp(-H0*r) / tan(pi*a) - exp(-L*r) / tan(pi*b))
                          + weights[:m] @ np.exp(-2*pi*T*r*n[:m]))
    return 2 * K**2 / (pi * (L**2 - H0**2) * H) * np.array(
        [10 * vacuum, 0.05 * thermal]
    )


def time_domain(X, end, order, count):
    # Terminal response to (y,z,f), where f contains the retarded drag
    # and any deterministic slip. Its initial value is -alpha*G*K*y_i.
    def adjoint(u, state):
        a, b, c = state
        return X**2*exp(-2*u)*b, -a + 3*b + G*K*c, K*c - b

    response = solve_ivp(adjoint, (end, 0.), [1., 0., 0.], method="Radau",
                         rtol=5e-12, atol=[1e-13, 1e-14, 1e-17], dense_output=True)
    if not response.success:
        raise ArithmeticError(response.message)
    A, B, C = response.y[:, -1]

    def weight(u):
        # Integration by parts on -b*(B_free' + h*B_free)/s leaves
        # (b' - 2*h*b)/s in the interior and alpha*b(0)/s(0) at the start.
        a, _, c = response.sol(u)
        return (-a + G*K*c) * X**1.5 * np.exp(-H0*u)

    nodes, quadrature = roots_legendre(order)
    cuts = np.array([0., 1e-5, 1e-4, 1e-3, .01, .1, 1., 4., 10., end])
    half = np.diff(cuts)[:, None] / 2
    r = (cuts[:-1, None] + half*(1 + nodes)).ravel()
    dr = (half*quadrature).ravel()
    cov = correlations(np.r_[0., r], count)

    # Integrate one triangle of the time square by lag r and earlier time t.
    points, weights = roots_legendre(2 * order)
    autocorrelation = np.empty_like(r)
    for j, lag in enumerate(r):
        scale = (end - lag) / 2
        t = scale * (1 + points)
        autocorrelation[j] = scale * (weights @ (weight(t) * weight(t + lag)))
    interior = 2 * (cov[:, 1:] @ (dr * autocorrelation))
    cross = 2 * (cov[:, 1:] @ (dr * weight(r)))
    for alpha in (0, 1):
        initial = alpha * B * X**1.5
        noise = interior + initial*cross + initial**2*cov[:, 0]
        launch = np.array([A - alpha*G*K*C, B])
        seed = launch @ np.array([[1 + X**2, -X**2], [-X**2, X**4]]) @ launch
        yield np.r_[seed, noise, seed + noise.sum()]


if __name__ == "__main__":
    print("X alpha  seed          vacuum         warm           sum           "
          "max |refinement|  max |difference|")
    for X in (2., 5.):
        first = time_domain(X, 16., 32, 2048)
        second = time_domain(X, 20., 48, 4096)
        for alpha, (low, high) in enumerate(zip(first, second)):
            table = results(H, TAU, X, T, alpha)
            reference = np.array([table[key] for key in
                                  ("seed", "vacuum", "warm", "variance")])
            change = np.max(np.abs(low - high))
            error = np.max(np.abs(reference - high))
            print(f"{X:g}   {alpha}   " + " ".join(f"{v:13.10f}" for v in high)
                  + f"   {change:.2e}          {error:.2e}")
            if not (change < 2e-8 and error < 2e-9):
                raise ArithmeticError("late covariance check failed")
