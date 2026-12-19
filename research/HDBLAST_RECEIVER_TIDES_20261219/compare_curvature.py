"""Compare metric and curvature evolution at all metric grid nodes."""
import runpy
from pathlib import Path
import numpy as np


def check():
    here = Path(__file__).resolve().parent
    metric = runpy.run_path(str(here/'wall.py'))['solve']
    fluid = runpy.run_path(str(here/'weyl.py'))['solve']
    gas = runpy.run_path(str(here/'gas.py'))['solve']
    # w in wall.py is an angular shift. w in the curvature programs
    # denotes the receiver-normalized Wplus. Compare like quantities.
    names = {k: k for k in ('u', 'tau', 'r', 'alpha', 'R', 'delta', 'M',
                            'T', 'Pgeo', 'hgeo', 'dgeo', 'R3geo', 'R4geo')}
    names.update(u='t', d='D', E4='Weyl', Wplus='w', Wminus='z', shear='S')
    perfect = [(ell, rate, None) for ell in [2, 4] for rate in [.25, 1., 4.]]
    kinetic = [(2, 1., g) for g in [0., .19973, .19974, 1., 3., 10., 100.]]
    for ell, rate, gamma in perfect+kinetic:
        a = metric(n=39, ell=ell, rate=rate, gamma=gamma)
        if gamma is None:
            b, residual = fluid(n=57, ell=ell, rate=rate)
            fields = names
        else:
            b, residual = gas(n=57, rate=rate, gamma=gamma)
            fields = dict(names, Pi='Pi')
        errors = {}
        for k, v in fields.items():
            fit = np.polynomial.Legendre.fit(b['t'], b[v], b['t'].size-1)
            errors[k] = np.max(abs(a[k]-fit(a['u'])))
        worst = max(errors, key=errors.get)
        assert np.isfinite(list(errors.values())).all()
        assert max(errors.values()) < 3e-8 and residual < 3e-8
        print('ell', ell, 'rate', rate, 'Gamma', gamma,
              'largest difference', worst, '%.4g' % errors[worst],
              'electric Weyl %.4g' % errors['E4'])
        if gamma in (.19973, .19974):
            sign = 1 if gamma == .19973 else -1
            assert min(sign*a['Pi'][-1], sign*b['Pi'][-1]) > 1e-10
            assert errors['Pi'] < 1e-12
            print('  stress endpoint %.9g %.9g' % (a['Pi'][-1], b['Pi'][-1]))


if __name__ == '__main__':
    check()
