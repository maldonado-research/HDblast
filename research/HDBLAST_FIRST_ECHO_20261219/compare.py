"""Cross two bulk solvers and tabulate the resulting emission coefficients."""
import csv
from pathlib import Path
from types import SimpleNamespace
import argparse
import runpy
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
m = SimpleNamespace(**runpy.run_path(str(here/'echo.py')))
w = SimpleNamespace(**runpy.run_path(str(here/'curvature.py')))
inv = SimpleNamespace(**runpy.run_path(str(here/'inverse.py')))
CASES = [(ell, rate, None) for ell in (2, 4) for rate in (.25, 1., 4.)] + [
    (2, 1., gamma) for gamma in (0., 3., 100.)]
REPORT = ['Wgap', 'Wcore', 'electric', 'K', 'Z', 'power', 'patch', 'nu', 'F']
ERRORS = ['gap_error', 'core_error', 'electric_error']


def transform(t, z, ell):
    # Build the induced tide using curvature variables and the derivative of Z.
    D = (ell*(ell+2)-3)/w.e**2
    grad = np.polynomial.Legendre.fit(t, z['Z'], t.size-1).deriv()(t)
    psi = (w.c*z['kappa']-.5*z['E'])/D
    return {**z, 'power':z['proper'], 'patch':z['angular']/w.e**3,
            'electric':(-z['q']/2-grad-psi)/2}


def maxdiff(left, right, op, keys):
    return max(np.max(abs(op@left[k]-right[k])) for k in keys)


def compare(ell, rate, gas):
    low = m.solve(23, ell, rate, gas)
    high = m.solve(31, ell, rate, gas)
    x = high[0]
    u = x['u']
    assert np.all(np.diff(x['foot']) > 0)
    assert abs(x['foot'][-1]-.0985776948060475)<2e-12
    t, base, diff, foot, *_ = w.solve(29, ell, rate, gas)
    project = w.project(t, u)
    interp = m.evaluate(23)((u-m.RET)/(m.END-m.RET))
    grid = max(maxdiff(lo, hi, interp, hi) for lo, hi in zip(low, high))
    equations = max(max(abs(a[k])) for a in high for k in ERRORS)
    checks = ['K','Z','E','M','P','F','q','theta','bk','nu','kappa',
              'Wgap','Wcore','clock','electric','power','patch']
    offsets = [transform(t, z, ell) for z in [diff, base]]
    cross = max(maxdiff(lo, hi, project, checks)
                for lo, hi in zip(offsets, high))
    cut = max(abs(project@foot-x['foot']))
    power = max(abs(project@diff['proper']-x['power']))
    inferred, boundary = inv.infer(project@diff['proper'],
                                   project@offsets[0]['electric'], ell, rate)
    inverse = max(max(abs(inferred)), max(abs(boundary-x['boundary'])))
    local = m.solve(27, ell, rate, gas, .65)[0]
    time = maxdiff(x, local, m.evaluate(31)((local['u']-m.RET)/(m.END-m.RET)), checks)
    print(ell, rate, gas, 'grid %.3g equations %.3g cross %.3g foot %.3g power %.3g inverse %.3g prefix %.3g'
          % (grid, equations, cross, cut, power, inverse, time))
    assert max(grid, equations, cross, time) < 2e-9
    assert cut < 1e-11 and power < 2e-15 and inverse < 2e-12
    for instant in [.55, .60, .65, .70, .75, m.END]:
        at = m.evaluate(31)(np.array([(instant-m.RET)/(m.END-m.RET)]))[0]
        row = dict(ell=ell, rate=rate, gamma='fluid' if gas is None else gas,
                   u=instant, departure=at@x['foot'],
                   wall_age=at@x['wall_age'], wall_radius=at@x['wall_radius'])
        for key in REPORT:
            for prefix, profile in zip(['change_', 'base_', 'full_'], high):
                row[prefix+key] = at@profile[key]
        yield row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--write', action='store_true', help='Regenerate cases.csv')
    rows = [r for case in CASES for r in compare(*case)]
    path = here/'cases.csv'
    if p.parse_args().write:
        with path.open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with path.open() as stream:
        expected = list(csv.DictReader(stream))
    assert len(expected)==len(rows)==54
    for a, b in zip(rows, expected):
        assert a.keys()==b.keys()
        for key in a:
            if key in ('ell','rate','gamma'):
                assert str(a[key])==b[key]
            else:
                atol = 5e-17 if key in ('change_power','change_patch','change_F','change_nu') else 1e-10
                assert abs(a[key]-float(b[key])) < atol, (key,a[key],b[key])
    print(len(rows), 'rows verified')


if __name__ == '__main__':
    main()
