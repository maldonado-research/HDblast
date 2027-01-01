"""Initial preparation in the expanding velocity model, python3 -IB cost.py."""
from math import exp, inf, isinf, log, pi, tanh
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parent))
import transfer

H, TAU, X, TEMP = 0.282, 0.00343, 2.0, 72.0
HUBBLE = transfer.HUBBLE_WEIGHT
K = 1/(H*TAU)
LAMBDA = K-HUBBLE
G = np.array([10., 0.05])/H
D = (1+X**2)/X**3
ARGS = (H, TAU, X, TEMP)
A, TERMS, C = transfer.project(H, TAU, X)
B = sum(TERMS)
N = 2*np.arange(len(TERMS))


def profile(m, r, constant=None):
    """Return a and 1-a without cancellation."""
    if constant is not None:
        return constant, 1-constant
    if isinf(m):
        return 1., 0.
    return m*r/(D+m*r), D/(D+m*r)


def integrate(m, constant=None):
    """Adaptive quadrature over the physical oscillator frequency."""
    def integrand(w):
        c2 = (2/pi)*G*K**2*w*w/((w*w+HUBBLE**2)*(w*w+LAMBDA**2))
        r = np.array([1., 1/tanh(w/(2*TEMP))])/w
        a, rem = profile(m, r, constant)
        W = c2 @ (r*rem**2)
        shift = D*(c2*a**2).sum()
        I = np.sum((N+2*HUBBLE)*TERMS/(N+HUBBLE-1j*w))
        seed_change = (c2*a).sum()*I.imag/w
        noise = X**3*c2*r*abs(I-a*B)**2
        return np.array([W, shift, seed_change, noise[0], noise[1]])

    cuts = [0., HUBBLE, 10., TEMP, LAMBDA, 4*LAMBDA, inf]
    if 0 < m < inf:
        cuts.extend([m/D, (2*TEMP*m/D)**0.5])
    cuts = sorted(set(cuts))
    result = np.zeros(5)
    for lo, hi in zip(cuts, cuts[1:]):
        values, err = quad_vec(integrand, lo, hi, epsrel=2e-12, epsabs=1e-12)
        if err > 1e-8:
            raise ArithmeticError(err)
        result += values
    W, shift, seed_change, cold, hot = result
    adjusted = A-seed_change
    seed = (adjusted-X**2*B)**2+X**2*adjusted**2
    return np.array([1+D*W, (W+shift)/2, seed+cold+hot, seed, cold, hot])


def grid():
    """Precompute independent composite Gauss integrals for the multiplier."""
    nu, cold, hot = transfer.spectral(*ARGS, order=96)
    r = np.array([np.ones_like(nu), 1/np.tanh(nu/(2*TEMP))])/nu
    weights = np.array([cold, hot])
    n = N[:, None]
    I = ((n+2*HUBBLE)*TERMS[:, None]/(n+HUBBLE-1j*nu)).sum(axis=0)

    def evaluate(m):
        a, rem = profile(m, r)
        extra = (weights*rem**2).sum()
        shift = D*(weights*a*a/r).sum()
        adjusted = A-(weights*a/r * (I.imag/nu)).sum()
        seed = (adjusted-X**2*B)**2+X**2*adjusted**2
        noise = X**3*(weights*abs(I-a*B)**2).sum(axis=1)
        return np.array([1+D*extra, (extra+shift)/2, seed+noise.sum(),
                         seed, noise[0], noise[1]])
    return evaluate


def tail_checks():
    """Test logarithmic slopes with a separate log-frequency quadrature."""
    def measure(k, m):
        def values(t):
            w = exp(t)
            c2 = (2/pi)*G*k*k*w*w/((w*w+HUBBLE**2)*(w*w+(k-HUBBLE)**2))
            r = np.array([1., 1/tanh(w/(2*TEMP))])/w
            a, rem = profile(m, r)
            noise = c2 @ (r*rem**2)
            E = (noise + D*(c2*a**2).sum())/2
            return w*np.array([E*pi/G.sum(), noise*(m/(D*k))**2*pi/(2*G.sum())])
        return quad_vec(values, -40., 80., epsrel=1e-11, epsabs=1e-12)[0]

    slope_energy = (measure(1e10, 1.)[0]-measure(1e8, 1.)[0])/log(100.)
    slope_width = (measure(K, 1e12)[1]-measure(K, 1e10)[1])/log(100.)
    np.testing.assert_allclose([slope_energy, slope_width], 1., rtol=1e-6)
    print(f"Normalized logarithmic slopes E, W   {slope_energy:.8f} {slope_width:.8f}")


def main():
    field = ['initial_det', 'work', 'variance', 'seed', 'vacuum', 'warm']
    fast = grid()
    print('preparation              m           det            E'
          '           late        seed       cold        warm')
    for a in (0., 0.5, 1., 'least_work'):
        ref = transfer.results(*ARGS, prep=a, order=80)
        observed = integrate(1., constant=ref['alpha'])
        np.testing.assert_allclose(observed, [ref[key] for key in field],
                                   rtol=2e-11, atol=1e-11)
        if a == 'least_work':
            print(f"constant a={ref['alpha']:.7f}      -   ",
                  ' '.join(f'{v:11.6f}' for v in observed))
    for label in ['product', 'minimum', 10, 2, 1.1, 1.01, 'matched']:
        if isinstance(label, str):
            m = {'product': 0., 'minimum': 1., 'matched': inf}[label]
        else:
            m = exp(brentq(lambda p: fast(exp(p))[0]-label, 0, 25, xtol=1e-13))
        full = integrate(m)
        np.testing.assert_allclose(full, fast(m), rtol=2e-10, atol=1e-11)
        if not isinstance(label, str):
            np.testing.assert_allclose(full[0], label, atol=1e-10, rtol=0.)
            delta = m*1e-5
            diff = fast(m+delta)-fast(m-delta)
            np.testing.assert_allclose(diff[1]/diff[0], (1-m)/(2*D), rtol=2e-6)
        print(f'{str(label):>12}  {m:13.6g}   ', ' '.join(f'{v:11.6f}' for v in full))
    tail_checks()
    print('Four constant preparations and the frequency-dependent checks passed.')


if __name__ == '__main__':
    main()
