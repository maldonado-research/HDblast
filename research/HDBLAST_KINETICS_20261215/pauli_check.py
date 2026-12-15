"""Independent numerical test of the Pauli obstruction and angular identity."""
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.special import roots_legendre


def test(steps, order):
    v = runpy.run_path(str(Path(__file__).with_name('volterra_check.py')))
    t = np.linspace(0., .001, steps+1)
    births = v['BirthIntegral'](t, order)
    slope = np.zeros_like(t)
    for _ in range(12):
        depth = CubicSpline(t, slope).antiderivative()
        updated = v['rate'](t)*births.moments(depth)
        error = abs(updated-slope).max()
        slope = updated
    assert error < 1e-13
    low, width = (1-v['KAPPA'])/4, v['KAPPA']/2
    x,w = roots_legendre(order)

    def means(n, k):
        # All test momenta are on the common support for 0 <= u <= n.
        u = n*(1+x)/2
        s = (k*np.exp(-u)-low)/width
        assert 0 < s.min() <= s.max() < 1
        atten = np.exp(-2*u-(depth(n)-depth(u))/k)
        born = 4*v['C']*u/width*atten*w*n/2
        base = 40*v['BETA']/k**2
        iso = base*born.sum()/12
        lepton = base*(born @ (2*s))/12
        scalar = base*(born @ (2*(1-s)))/4
        assert abs(12*lepton+4*scalar-24*iso) < 1e-12
        return iso, lepton, scalar

    crossing = brentq(lambda n: means(n,.0000501)[0]-1,.000437,.00048,
                      xtol=1e-15)
    table = np.array([means(.0008,k) for k in [.0000501,.000052,.000054]])
    print('Fixed k = .0000501, crossing', crossing)
    print('Isotropic lepton, forward lepton, companion boson',table,sep='\n')
    assert np.all(table[:,0] > 1.43) and 1.75 < table[0,0] < 1.76
    assert np.all(table[:,1] < .0262) and table[0,2] > 6.42
    return np.r_[crossing,table.ravel()]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    np.testing.assert_allclose(test(128,32),test(512,96),rtol=1e-7,atol=1e-13)
