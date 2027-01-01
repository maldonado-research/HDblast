"""A massless de Sitter spectator with delayed drag and a separate hot bath."""
from math import exp, fsum, isfinite

GAMMA = 10.0
BATH = .05


def transfer(H, tau, X, *, projection=False):
    """Return seed and kick in S = seed + kick * (T/H) for zero initial memory."""
    if not (isfinite(H) and H > 0 and isfinite(tau) and tau >= 0 and 0 <= X <= 5):
        raise ValueError("Require H > 0, tau >= 0 and 0 <= X <= 5")
    d, g, q = H*tau, GAMMA/H, BATH/H
    # The jth entries already include X**(2*j).
    a, b = [1.], [1/(3+q+g)]
    for n in range(2, 82, 2):
        a.append(-X*X*b[-1]/n)
        b.append(a[-1]/(n+3+q+g/(1+n*d)))
        if abs(a[-1]) < 1e-22:
            break
    else:
        raise ArithmeticError("Projection series did not converge")
    A, B = fsum(a), fsum(b)
    if projection:
        return A, B
    seed = (A-X*X*B)**2 + (X*A)**2
    integral = X**3 * fsum(bj*bk/(3+2*(j+k))
                           for j, bj in enumerate(b) for k, bk in enumerate(b))
    return seed, 4*q*integral


def forward(H, tau, X, horizon=18.):
    """Independent forward integration of the seed and noise covariances."""
    import numpy as np
    from scipy.integrate import solve_ivp

    size = 3 if tau else 2
    initial = np.zeros((2, size, size))
    initial[0, :2, :2] = ((1+X**2, -X**2), (-X**2, X**4))
    M = np.zeros((size, size))
    M[0, 1] = 1.
    M[1, 1] = -(3+BATH/H)
    if tau:
        M[1, 2] = 1.
        M[2, 1:] = (-GAMMA/(H*H*tau), -1/(H*tau))
    else:
        M[1, 1] -= GAMMA/H

    def evolve(u, flat):
        x = X*exp(-u)
        M[1, 0] = -x*x
        cov = flat.reshape(initial.shape)
        rate = M @ cov + cov @ M.T
        rate[1, 1, 1] += 4*(BATH/H)*x**3
        return rate.ravel()

    sol = solve_ivp(evolve, (0., horizon), initial.ravel(), method="Radau",
                    rtol=2e-10, atol=2e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    return tuple(sol.y[:, -1].reshape(initial.shape)[:, 0, 0])


def check():
    H = .282
    largest = 0.
    print("H tau X seed kick forward_relative_error")
    for tau in (0., .003, .00343, .004, .005, .006, .01):
        for X in (2., 5.):
            row = transfer(H, tau, X)
            other = forward(H, tau, X)
            error = max(abs(a/b-1) for a, b in zip(other, row))
            if not error < 1e-9:
                raise ArithmeticError(f"Disagreement at tau={tau} and X={X}")
            largest = max(largest, error)
            print(f"{H} {tau:g} {X:g} {row[0]:.11g} {row[1]:.11g} {error:.3g}",
                  flush=True)
    print(f"Maximum relative discrepancy {largest:.3g}")


if __name__ == "__main__":
    check()
