"""Fixed-length proxy spectra and calibration checks. Run python3 -IB band.py."""
import argparse
import csv
from math import exp, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calibrate import KSTAR, PREPS, TARGET, TAUS, theta
from history import run
from transfer import coefficients, results


def maximum(poly):
    """Exact location candidates for a quadratic maximum on [0,1]."""
    a, b, c = poly
    candidates = [a, a + b + c]
    if c < 0 and 0 < -b/(2*c) < 1:
        candidates.append(a - b*b/(4*c))
    return max(candidates)


def branch(segment, tau, X, C, lo, hi):
    """Along the pivot calibration curve the length varies, while k is fixed."""
    polynomials, optimal, lengths = [], [], []
    for t in np.linspace(lo, hi, 141):
        N, H, _, _, _, v, r, _, _ = segment(t)
        ell = (2*exp(N)*H/(KSTAR*C))**2
        lengths.append(ell)
        T = theta(r)*sqrt(ell)/H
        required = TARGET*24*pi*pi*v*v*ell**2/H**4
        seed, cold, hot, var, shift = coefficients(H, tau, X, T, order=80)
        poly = (seed + cold + hot)/required
        polynomials.append(poly)
        alpha = var/(var + shift)
        optimal.append(poly @ np.array([1., alpha, alpha**2]))
    # Maximize next ratio minus a multiple of the preceding one. This
    # includes every fixed shear in [0,1], plus the varying optimum below.
    start = -maximum(-polynomials[0])
    finish = maximum(polynomials[-1])
    factor = 0.8
    gap = max(maximum(y-factor*x) for x, y in zip(polynomials, polynomials[1:]))
    assert np.min(np.diff(lengths)) > 0 and start > 1 > finish
    assert gap < 0 and np.all(np.array(optimal[1:]) < factor*np.array(optimal[:-1]))
    return start, finish


def derivatives(log_power, h):
    ml, m, center, p, pl = (log_power(j*h) for j in range(-2, 3))
    return np.array([1 + (ml - 8*m + 8*p - pl)/(12*h),
                     (-ml + 16*m - 30*center + 16*p - pl)/(12*h*h)])


def spectrum(segment, row, lo, hi, order):
    """Vary k at fixed length and geometry. Re-solve the crossing for each k."""
    tau, X, ell, C, alpha = (float(row[key]) for key in
                             ('tau', 'X', 'ell', 'C_Mpc', 'alpha'))
    pivot = log(KSTAR*C*sqrt(ell)/2)
    samples = {}

    def evaluate(offset):
        if offset in samples:
            return samples[offset]

        def crossing(t):
            N, H = segment(t)[:2]
            return N + log(H) - pivot - offset

        t = brentq(crossing, lo, hi, xtol=1e-12)
        N, H, _, _, _, v, r, _, _ = segment(t)
        T = theta(r)*sqrt(ell)/H
        norm = H**4/(24*pi*pi*v*v*ell**2*TARGET)

        def power(a):
            return log(norm * results(H, tau, X, T, a, order)['variance'])

        fixed = power(alpha)
        varying = power('least_work') if row['prep'] == 'least_work' else fixed
        samples[offset] = np.array([fixed, varying])
        return samples[offset]

    assert np.max(abs(evaluate(0))) < 2e-6
    stencils = np.array([derivatives(evaluate, step) for step in (.2, .1, .05)])
    N0 = float(row['pivot_N'])
    initial = brentq(lambda t: segment(t)[0]-N0+log(X), lo, hi)
    _, Hi, _, _, _, _, ri, _, _ = segment(initial)
    ratios = [Hi/float(row['H']), theta(ri)*sqrt(ell)/Hi/float(row['T_over_H'])]
    return stencils, ratios


def report(label, samples):
    samples = np.array(samples)
    print(label, '  lower', np.min(samples, axis=0), '  upper', np.max(samples, axis=0))


def main(show_rows):
    with (HERE/'fits.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len(TAUS)*2*len(PREPS) == 120
    checks, variations, stencils, alt, keys = [], [], [], [], []
    for tau in TAUS:
        chosen = [r for r in rows if float(r['tau']) == tau]
        assert {(float(r['X']), r['prep']) for r in chosen} == {
            (X, prep) for X in (2., 5.) for prep in PREPS
        }
        for method, order in [('LSODA', 80), ('Radau', 96)]:
            if method == 'Radau' and tau not in (.001, .00343, .01):
                continue
            track = []
            _, status, residual, events = run(tau, True, method, track=track)
            assert status == 'slow' and residual < 1e-9
            segment = track[-1]
            lo = max(events['off'][0], events['turn'][0])+.1
            hi = brentq(lambda t: segment(t)[0]-19., lo, events['end'][0])
            if method == 'LSODA':
                for X in (2., 5.):
                    checks.append(branch(segment, tau, X, float(chosen[0]['C_Mpc']), lo, hi))
            for j, row in enumerate(chosen):
                values, ratios = spectrum(segment, row, lo, hi, order)
                if method == 'Radau':
                    alt.append(abs(values[-1]-stencils[-len(chosen)+j][-1]))
                    continue
                keys.append((float(row['X']), row['prep']))
                variations.append(ratios)
                stencils.append(values)
                if show_rows or tau == .00343:
                    print(tau, *keys[-1], 'ns, running', *values[-1, :, 0],
                          'varying optimum difference', *(values[-1, :, 1]-values[-1, :, 0]))
    values = np.array(stencils)
    np.set_printoptions(precision=10)
    report('first and last ratio bounds', checks)
    report('Hi/H and (T/H)i/(T/H)', variations)
    report('ns, running', values[:, -1, :, 0])
    for key in sorted(set(keys)):
        report(str(key), values[[k == key for k in keys], -1, :, 0])
    changed = np.array([prep == 'least_work' for X, prep in keys])
    report('reoptimization minus fixed',
           values[changed, -1, :, 1]-values[changed, -1, :, 0])
    errors = np.max(abs(np.diff(values, axis=1)), axis=(0, 3))
    repeat = np.max(alt, axis=(0, 2))
    print('largest successive stencil changes in ns, running', errors)
    print('largest independent solver changes in ns, running', repeat)
    assert np.max(errors[-1]) < 1e-8 and np.max(repeat) < 1e-8


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rows', action='store_true', help='Show all 120 fitted rows')
    main(parser.parse_args().rows)
