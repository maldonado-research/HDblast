"""Compare first-order receiver models, characteristic solvers and sign tests."""
import csv
from pathlib import Path
import sys
import runpy
from types import SimpleNamespace
from contextlib import redirect_stdout
import numpy as np
from numpy.polynomial import Chebyshev as Poly

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def module(name):
    return SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name(name))))


metric, curvature, gas = map(module, ('wall.py', 'weyl.py', 'gas.py'))
T = metric.T6
mapping = dict(tau='tau', r='r', R='R', d='D', T='T', M='M', delta='delta',
               alpha='alpha', shear='S', Wplus='w', Wminus='z', E4='Weyl',
               R3geo='R3geo', R4geo='R4geo', dgeo='dgeo', Pgeo='Pgeo',
               hgeo='hgeo', geodesic='geodesic', Pi='Pi')


def polynomial(data, key):
    u = data['u']
    return Poly.fit(u, data[key], len(u)-1, domain=[0., T])


def crossings(data, key):
    # Ignore the poorly conditioned multiple roots at the idealized switch.
    f = polynomial(data, key)
    roots = [p.real for p in f.roots()
             if abs(p.imag) < 1e-8 and .002 < p.real < T]
    for p in roots:
        assert f(p-1e-6)*f(p+1e-6) < 0
    return roots


def compare(ell, rate, gamma):
    lo = metric.solve(27, ell, rate, gamma=gamma)
    hi = metric.solve(35, ell, rate, gamma=gamma)
    if gamma is None:
        c, residual = curvature.solve(57, ell, rate)
        c['Pi'] = 0*c['t']
    else:
        c, residual = gas.solve(57, rate, gamma)
    c['geodesic'] = (c['w']+c['z']+2*c['y'])/4+(3*c['R']-metric.B)*c['Pi']
    refinement = max(max(abs(polynomial(lo, k)(hi['u'])-hi[k])) for k in mapping)
    different = max(max(abs(polynomial(hi, k)(c['t'])-c[mapping[k]])) for k in mapping)
    assert max(refinement, different, residual) < 2e-8
    assert max(abs(hi['emitter'])) < 1e-10
    for key in ['gwall_error', 'seam', 'w_seam']:
        assert max(abs(hi[key])) < 2e-9
    assert abs(hi['r'][-1]-6) < 1e-11
    away = hi['u'] > .1
    jump = max(abs(hi['jump_grid'][away]-hi['jump_exact'][away]))
    assert jump < 1e-6 and abs(hi['jump_exact'][-1]+.03530890558) < 1e-9
    result = dict(ell=ell, rate=rate, gamma='fluid' if gamma is None else gamma)
    for key in ('Wgap', 'Wplus', 'E4', 'geodesic', 'dgeo', 'R3geo'):
        result[key+'_end'] = '%.10g' % hi[key][-1]
        xs = crossings(hi, key)
        ys = crossings(lo, key)
        assert len(xs) == len(ys) and len(xs) <= 1
        if xs:
            assert abs(xs[0]-ys[0]) < 1e-6
        result[key+'_u'] = '%.9f' % xs[0] if xs else ''
    assert not result['Wplus_u'] and result['E4_u']
    result['Pi_end'] = '%.10g' % hi['Pi'][-1]
    result['E4_r'] = '%.8f' % polynomial(hi, 'r')(float(result['E4_u']))
    print(ell, rate, gamma, 'E4 zero', result['E4_u'], 'deviation', result['geodesic_end'],
          'refine, independent, jump errors', '%.3g %.3g %.3g' % (refinement, different, jump))
    return result


def initial_tests():
    # Extract the first nonvanishing coefficients from the one-sided data.
    # Use moderate order to avoid excessive amplification of roundoff.
    for n in [23, 27]:
        fluid, free, mid = [metric.solve(n, gamma=g) for g in (None, 0, 3)]
        D = metric.nodes(n, T)[2]/free['N'][:, None]

        def term(f, k):
            for j in range(1, k+1):
                f = (D@f)/j
            return f[0]

        s = 2*metric.launch.sigma0*(metric.e/metric.CATCH)**3/free['N'][0]**2
        for d, factor in [(fluid, 2), (free, 1.2), (mid, 1.2)]:
            assert abs(term(d['dgeo'], 1)-s) < 1e-9
            assert abs(term(d['E4'], 1)+.006837342638) < 1e-7
            assert abs(term(d['Wplus'], 1)+.02734937055) < 2e-6
            assert abs(term(d['Wplus']-d['Wminus'], 2)/s-factor) < 1e-4
        values = np.array([term(free['Pi'], 3), term(free['E4']-fluid['E4'], 2),
                           term(mid['E4']-free['E4'], 3),
                           term(free['R3geo']-fluid['R3geo'], 4),
                           term(free['dgeo']-fluid['dgeo'], 5)])/s
        print(n, 'gas minus fluid or free, normalized Taylor tests', values)
        exact = [1/15, -.1, .1, 40/(45*metric.CATCH**4), 40/(1350*metric.CATCH**4)]
        assert np.allclose(values, exact, rtol=.05, atol=1e-5)
        assert max(abs(values[:3]-np.array(exact[:3]))) < 3e-5


def brackets():
    # Signs at either end of each bracket, checked with both formulations.
    for field, gamma, left, right, sign in [
            ('geodesic', None, 3.99481, 3.99483, -1),
            ('geodesic', 0, 3.33315, 3.33317, -1),
            ('dgeo', None, 2.76578, 2.76579, 1),
            ('Pi', 'scan', .19973, .19974, 1)]:
        for x, direction in [(left, sign), (right, -sign)]:
            rate, g = (1, x) if gamma == 'scan' else (x, gamma)
            m = metric.solve(33, 2, rate, gamma=g)
            c, _ = curvature.solve(57, 2, rate) if g is None else gas.solve(57, rate, g)
            c['geodesic'] = (c['w']+c['z']+2*c['y'])/4+(3*c['R']-metric.B)*c.get('Pi', 0)
            print(field, 'rate', rate, 'gamma', g, '%.8g %.8g' % (m[field][-1], c[field][-1]))
            assert min(direction*y[field][-1] for y in [m, c]) > 1e-11
        if field == 'Pi':
            assert max(m['Pi']) > 7e-5
    d = metric.solve(33, gamma=.19973536)
    assert abs(d['Pi'][-1]) < 2e-10
    assert d['E4'][-1] > 1.05*metric.solve(33)['E4'][-1]


def rate_scan():
    # The 41 rates used for the illustrated brief, page 6.
    errors = []
    for g in np.linspace(0., 10., 41):
        m = metric.solve(37, gamma=g)
        z, res = gas.solve(57, 1., g)
        a, = crossings(m, 'E4')
        b, = crossings(dict(u=z['t'], E4=z['Weyl']), 'E4')
        assert res < 3e-8
        errors.append(abs(a-b))
        print("gamma %.2f E4 crossing %.12g %.12g" % (g, a, b))
    print("Peak label discrepancy", max(errors))
    assert max(errors) < 1e-8


def main():
    cases = [(l, q, None) for l in [2, 4] for q in [.25, 1, 4]]
    cases += [(2, 1, g) for g in (0, 1, 3, 10)]
    cases += [(2, 3.6, g) for g in (None, 0, 1, 3)]
    rows = {case: compare(*case) for case in cases}
    f, g0, g3 = [rows[2, 1, g] for g in (None, 0, 3)]
    assert 0 < float(g3['E4_u']) < float(g0['E4_u']) < float(f['E4_u']) < float(f['Wgap_u'])
    assert not rows[4, 1, None]['Wgap_u'] and not f['geodesic_u']
    assert float(rows[2, 3.6, 0]['geodesic_end']) > 0 > float(rows[2, 3.6, 3]['geodesic_end'])
    initial_tests()
    brackets()
    rate_scan()
    if "--csv" in sys.argv:
        writer = csv.DictWriter(sys.__stdout__, list(f), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows.values())
    else:
        with Path(__file__).with_name('cases.csv').open() as fp:
            ref = list(csv.DictReader(fp))
        assert len(ref) == len(rows)
        for old, new in zip(ref, rows.values()):
            for k, x in new.items():
                if str(x) in ('fluid', ''):
                    assert old[k] == x
                else:
                    assert abs(float(old[k])-float(x)) < 2e-7
    print('Receiver comparison passed.')


if __name__ == '__main__':
    with redirect_stdout(sys.stderr if "--csv" in sys.argv else sys.stdout):
        main()
