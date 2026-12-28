"""Independent activation times from the uniform-radius solution at 128 levels."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import brentq

here = Path(__file__).resolve().parent
prior = here.parent / 'HDBLAST_INDUCED_EXPANSION_20261228'
sys.path.insert(0, str(prior))
from independent import run, sources

with (prior / 'matches.csv').open() as f:
    lower, upper = [float(q['factor']) for q in csv.DictReader(f)]
factors = {'nominal': 1., 'lower': lower, 'middle': .91, 'upper': upper}


def solve(src, label, cells, refine, eps):
    n = np.arange(1., 129.)
    return run(cells, *sources[src], end=.4, modes=128, refine=refine,
               threshold=.0055*factors[label], squeeze=(eps/n)*(n == 10))


def signed_curve(h, factor):
    radius, k = h[:, 4], h[:, 24]
    assert np.isfinite(h).all() and np.diff(radius).min() > 0 and k.min() > 0
    trace, speed = h[:, 27:31], h[:, 31:35]
    t2 = (.0055*factor)**2
    x = np.sum(trace*trace, axis=1)/t2 - 1
    dx = 2*np.sum(trace*speed, axis=1)/(radius*k*t2)
    np.testing.assert_allclose(np.maximum(x, 0)**3, h[:, 38], atol=1.e-13, rtol=1.e-13)
    return CubicHermiteSpline(radius, x, dx), x


def crossings(h, label):
    """Find all roots of the piecewise Hermite interpolation of the signed excess."""
    curve, x = signed_curve(h, factors[label])
    radius = h[:, 4]
    assert x[0] < 0 and x[-1] < 0 and h[-1, 0] == .4
    r = curve.roots(extrapolate=False)
    j = np.flatnonzero(np.diff(x > 0))
    assert len(r) == len(j) and len(r) in (2, 4)
    assert np.all((radius[j] < r) & (r < radius[j+1]))
    slope = curve(r, 1)
    assert np.all(slope*(-1.)**np.arange(len(j)) > 3)
    extrema = curve.derivative().roots(extrapolate=False)
    gap = np.min(abs(curve(extrema)))
    assert gap > .04
    clocks, error = [], []
    for i, root in zip(j, r):
        # Local interpolation excludes any tiny fractional step at the end.
        s = slice(i-3, i+5)
        clocks.append(CubicSpline(radius[s], h[s][:, [0, 14, 15]])(root))
        check = brentq(CubicSpline(radius[s], x[s]), radius[i], radius[i+1], xtol=1.e-15)
        error.append(abs(root-check))
    assert max(error) < 3.e-8
    defects = np.max(abs(h[:, [9, 20, 21, 23, 26, 48]]), axis=0)
    return curve, r, slope, clocks, error, gap, defects


def critical(refine, bracket, evaluate):
    """Locate a tangency in the interior trough for source B at 320 cells."""
    minima = {}

    def value(factor):
        if factor not in minima:
            curve = evaluate(refine, factor)
            roots = curve.derivative().roots(extrapolate=False)
            (x,) = roots[(roots > 3.02) & (roots < 3.25)]
            assert curve(3.02) > 0 and curve(3.25) > 0 and curve(x, 2) > 0
            minima[factor] = (x, float(curve(x)), float(curve(x, 2)))
        return minima[factor][1]

    assert value(bracket[0]) > 0 > value(bracket[1])
    factor = brentq(value, *bracket, xtol=1.e-12)
    x, y, curvature = minima[factor]
    assert abs(y) < 1.e-9
    return dict(cells=320, refine=refine, factor=factor, R=x, X=y, d2X_dR2=curvature,
                lo=bracket[0], hi=bracket[1], min_lo=value(bracket[0]), min_hi=value(bracket[1]))


def trough(refine, factor):
    h = run(320, *sources['B'], end=.285, modes=128, refine=refine, threshold=.0055*factor)
    assert h[-1, 4] > 3.25
    return signed_curve(h, factor)[0]


def study(full, simulator=solve, scan=trough):
    rows, changes, tangencies = [], [], []
    endpoints = {}
    grids = [(320, 1)] if not full else [(160, 1), (320, 1), (320, 2), (640, 1)]
    for cells, refine in grids:
        tests = [('B', 'nominal')]
        if full:
            tests += [('B', s) for s in ('lower', 'middle', 'upper')]
            if cells <= 320 and refine == 1:
                tests.append(('A', 'nominal'))
        for src, label in tests:
            def evaluate(eps):
                return crossings(simulator(src, label, cells, refine, eps), label)
            curve, r, slope, clocks, error, gap, defects = evaluate(0.)
            if src == 'B' and cells == 320 and refine == 1:
                endpoints[factors[label]] = curve
            for i, (root, speed, (u, tau, eta), dr) in enumerate(zip(r, slope, clocks, error)):
                rows.append(dict(source=src, case=label, cells=cells, refine=refine,
                                 event=i+1, R=root, u=u, tau=tau, eta=eta, dX_dR=speed,
                                 spline_difference=dr, min_abs_X_at_extrema=gap,
                                 **dict(zip(('mass', 'matter', 'charge', 'acceleration',
                                             'trace', 'quantum'), defects))))
            if not full or src != 'B' or cells != 320 or label not in ('nominal', 'middle'):
                continue
            for eps in ([1.e-4, 5.e-5] if refine == 1 else [1.e-4]):
                p, rp, *_ = evaluate(eps)
                m, rm, *_ = evaluate(-eps)
                assert len(rp) == len(rm) == len(r)
                direct = (rp-rm)/(2*eps)
                implicit = -(p(r)-m(r))/(2*eps*slope)
                assert abs(direct[0]) < 1.e-8
                np.testing.assert_allclose(direct, implicit, rtol=1.e-6, atol=1.e-8)
                for i, dr in enumerate(direct):
                    changes.append(dict(case=label, cells=cells, refine=refine, event=i+1,
                                        epsilon=eps, R_plus=rp[i], R_minus=rm[i],
                                        dR_deps=dr, implicit=implicit[i]))
    if full:
        def lookup(refine, factor):
            if refine == 1 and factor in endpoints:
                return endpoints[factor]
            return scan(refine, factor)
        first = critical(1, (.91, upper), lookup)
        c = first['factor']
        tangencies = [first, critical(2, (c-1.e-6, c+1.e-6), lookup)]
    return rows, changes, tangencies


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--full', action='store_true', help='include all grids and ratio perturbations')
    cli.add_argument('--write', action='store_true', help='regenerate CSV files with --full')
    args = cli.parse_args()
    if args.write and not args.full:
        cli.error('--write requires --full')
    for file, rows in zip(('switch.csv', 'switch_response.csv', 'switch_tangency.csv'), study(args.full)):
        if not rows:
            continue
        if args.write:
            with (here / file).open('w', newline='') as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
                writer.writeheader()
                writer.writerows(rows)
        with (here / file).open() as stream:
            reference = list(csv.DictReader(stream))
        if not args.full:
            reference = [q for q in reference if q['case'] == 'nominal' and q['source'] == 'B'
                         and q['cells'] == '320' and q['refine'] == '1']
        assert len(reference) == len(rows)
        for a, b in zip(rows, reference):
            for key, value in a.items():
                if key in ('source', 'case', 'event', 'cells', 'refine'):
                    assert str(value) == b[key]
                elif key in ('factor', 'lo', 'hi'):
                    assert abs(value-float(b[key])) < 1.e-9
                elif key == 'd2X_dR2':
                    np.testing.assert_allclose(value, float(b[key]), rtol=3.e-6)
                else:
                    np.testing.assert_allclose(value, float(b[key]), rtol=1.e-7, atol=2.e-9)
        print(file, len(rows), 'rows checked')


if __name__ == '__main__':
    main()
