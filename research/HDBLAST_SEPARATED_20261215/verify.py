"""Compare finite-distance propagation, absorbing boundaries and the phase average."""
import json
import os
from pathlib import Path
import re
from runpy import run_path

if not __debug__:
    raise RuntimeError('Enable assertions')
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.special import roots_legendre

ROOT = Path(__file__).resolve().parent
two = run_path(str(ROOT/'two.py'))
mix = run_path(str(ROOT/'cascade.py'))


def compare_phase_only(d):
    # The separated-slab approximation at FINITE gap retains coherent recrossings.
    one = mix['One']()
    p = np.zeros(len(d))
    x, w = roots_legendre(12)
    for e, weight in zip(5+.001*x, w/2):
        (ra, ta, rb, _), (ga, gb) = mix['pair'](one, e, True)
        k = np.sqrt(20*(e+.125*np.array([0., 1., 1., 2.])))
        for i, gap in enumerate(d):
            z = np.diag(np.exp(1j*k*gap))
            right = z @ np.linalg.solve(np.eye(4)-ra@z@rb@z, ta[:, 0])
            left = z@rb@right
            p[i] += weight*(mix['norm2'](ga@left)+mix['norm2'](gb@right))
    return p


def check_data(rows):
    expected = np.loadtxt(ROOT/'gaps.csv', delimiter=',', skiprows=1)
    assert list(expected[:, 0]) == list(two['GAPS'])
    err = np.max(abs(rows-expected[:, 1:]), axis=0)
    assert max(err[:2]) < 1e-10 and max(err[2:]) < 1e-12
    web = (ROOT.parent.parent/'site/separated/index.html').read_text()
    raw = re.search(r'<script type="application/json" id="gaps">(.*?)</script>', web, re.S)
    assert np.array_equal(np.array(json.loads(raw[1])), expected)


def main():
    run_path(str(ROOT/'count.py'))['certify']()
    rows = two['main']()
    independent = compare_phase_only(two['GAPS'])
    phase_error = max(abs(rows[:, 3]-independent))
    print('Ground exchange vs isolated scattering amplitudes %.4g' % phase_error)
    assert phase_error < 5e-13
    large = mix['main']()
    assert abs(large['P']-1.21364238e-8) < 1e-15
    assert abs(large['first']-1.12652371e-8) < 1e-15
    print('Contact / infinite gap %.8g' % (rows[0, 2]/large['P']))
    estimates = run_path(str(ROOT/'absorb_pair.py'))['main']()
    field = two['Intervals'](5., *two['GRIDS'][-1][:3])
    err = max(abs(field.scatter(d)[2]-value) for d, value in estimates.items())
    print('Finite-gap guided current vs integrated absorber, E=5, max difference %.4g' % err)
    assert len(estimates) == 5 and err < 5e-11
    check_data(rows)
    print('Checked all ten gaps, the site data and the packet limit.')


if __name__ == '__main__':
    main()
