"""Test an unscreened, linear gauge mode on a cold pulse. See vacuum.md."""
from math import asinh, expm1, floor, isfinite, log, pi, sqrt
from pathlib import Path
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
START, END, A_MAX, AU_MIN = .0008, .005, 4.71, .50
M4, L = 2.435e18, 50e-6/1.973269804e-16  # GeV, GeV^-1


def window(history):
    """Bracket both ends, including adjacent knots. Bound the linear interpolants."""
    t, a, phi, u, rad = np.asarray(history)[:, [1, 2, 15, 17, 18]].T
    if not (np.all(np.isfinite(t)) and np.all(np.diff(t) > 0) and
            t[0] < START < END < t[-1] and np.all(rad == 0)):
        raise ValueError("Expected a cold launch covering the test interval")
    i, j = np.searchsorted(t, [START, END])
    s = slice(i-1, j+1)
    au_floor = float(min(a[s])*min(u[s]))
    if not (np.all((0 < a[s]) & (a[s] <= A_MAX)) and
            np.all((0 <= phi[s]) & (phi[s] <= .0012)) and
            np.all((0 < u[s]) & (u[s] < .16)) and au_floor >= AU_MIN):
        raise ArithmeticError("Pulse does not satisfy the assumed bounds")
    return dict(au_floor=au_floor, a_max=float(max(a[s])),
                u_max=float(max(u[s])), dt_max=float(max(np.diff(t[s]))))


def bound(K, alpha=.05, kappa=1e-5, g_star=16):
    """Conditional single-mode lower bound. Never exponentiate the large growth."""
    if not all(isfinite(x) and x > 0 for x in (K, alpha, kappa, g_star)):
        raise ValueError("Expected positive finite parameters")
    D = pi*pi*g_star/30
    C = (6/D)**.25*sqrt(M4*L)
    f = sqrt(kappa*C**3/K)/L
    coupling = sqrt(6)*M4*alpha/(2*pi*f)
    n = floor(AU_MIN*coupling/2)
    if n < 2:
        raise ValueError("The selected harmonic is absent on S^3")
    beta = sqrt(n*(AU_MIN*coupling-n))
    z = beta*(END-START)/A_MAX
    # log[sinh(z/2)^2] = z + 2 log[(1-exp(-z))/2]
    ln_N = z + 2*log(-expm1(-z)/2)
    weight = n/(12*pi*pi*(M4*L)**2*A_MAX**4)
    return dict(K=K, f_GeV=f, n=n, coupling=coupling,
                momentum_floor_GeV=n/(L*A_MAX), beta=beta, exponent_floor=z,
                log10_density_floor=(ln_N+log(weight))/log(10),
                duration_to_unit_bound=2*A_MAX*asinh(1/sqrt(weight))/beta)


def check():
    """The sharp constant case has beta=n. Inverse half-squeezing saturates."""
    for z in (.01, .5, 2., 6.):
        c, s = np.cosh(z/2), np.sinh(z/2)
        F = np.array([[c, s], [s, c]])
        first = np.linalg.inv(F)
        transfer = F @ F
        last = transfer @ first
        norm = np.linalg.norm(transfer, 2)
        for matrix in (first, last):
            N = (np.sum(matrix**2)-2)/4
            if abs(asinh(sqrt(N)) - .5*log(norm)) > 1e-10:
                raise ArithmeticError("Squeeze normalization")
    for K in (.0001, 1000, 10000):
        if bound(K)['log10_density_floor'] <= 50:
            raise ArithmeticError("Single-mode consistency test changed")


if __name__ == "__main__":
    check()
    for value in (1000, 10000):
        print(json.dumps(bound(value), allow_nan=False))
    for steps in map(int, sys.argv[1:]):
        run = runpy.run_path(str(HERE/'launch.py'))['run']
        for mixture in (0, 1):
            trace = run(steps, mixture, trace=True)['history']
            print(json.dumps(dict(steps=steps, mixture=mixture, **window(trace)),
                             allow_nan=False), flush=True)
