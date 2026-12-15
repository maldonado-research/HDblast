"""Exact one-sided arithmetic and direct small-area checks for volume.md."""
from fractions import Fraction as F
from math import factorial, sqrt
from pathlib import Path
import runpy

import numpy as np


def arctan_interval(q):
    # Alternating series for atan(1/q), ending on a negative term.
    partial = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(16))
    return partial, partial+F(1, 33*q**33)


def main():
    a, b = arctan_interval(5), arctan_interval(239)
    pi_lo, pi_hi = 16*a[0]-4*b[1], 16*a[1]-4*b[0]
    assert F('3.1415926535') < pi_lo < pi_hi < F('3.141592654')
    z = F(1, 2000)
    u = (z + z*z/(2*(1-z/3)))/(10*F('5.1e-7'))
    assert u < F('98.064')
    upper = F('98.064')**2/(98**2*24*(2*pi_lo)**3)
    assert upper < F('0.012970')**2
    tails = [(2*upper)**j/factorial(j)**2 for j in (1, 2, 3)]
    assert tails[-1] < F('1.058e-12') and sum(tails) < F('0.000336421')
    print('Upper estimates for area, mean and three-pair probability',
          sqrt(upper), float(sum(tails)), float(tails[-1]))

    ref = runpy.run_path(str(Path(__file__).with_name('overlap.py')))
    rng = np.random.default_rng(24)
    terms = ref['build']()
    start = ref['ket'](1,1,1, 0,0, 0,0, 0,0).astype(complex)
    count = (ref['bp']+ref['bm'])[ref['ACTIVE']]
    for _ in range(32):
        psi = start.copy()
        for step in range(8):
            g = rng.normal(size=(3, 2))+1j*rng.normal(size=(3, 2))
            g *= sqrt(upper)/(8*np.linalg.norm(g, axis=1).sum())
            block = np.einsum('ij,ijkl->kl', g, terms)
            e, v = np.linalg.eigh(block+block.conj().T)
            assert abs(e).max() <= sqrt(2*upper)/8 + 1e-14
            psi = v @ (np.exp(-1j*e)*(v.conj().T @ psi))
        assert abs(np.linalg.norm(psi)-1) < 1e-13
        for j, tail in enumerate(tails, 1):
            assert np.linalg.norm(psi[count>=j]) <= sqrt(tail)+1e-13
    print('32 overlapping complex pulse schedules passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
