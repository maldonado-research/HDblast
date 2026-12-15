"""Direct complex Lindblad evolution on all 1,554 contrast nodes.

Run python3 -I -B independent.py with NumPy and SciPy. This numerical
cross-check uses the original complex memory matrices and explicit Pauli
kicks. The sibling bounds.py provides comparison values only.
"""
from math import acos, cos, sin, sqrt
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

I = np.eye(2, dtype=complex)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])
INITIAL = np.kron(np.diag([1., 0., 0., 0., 0.]), I/2)
FRACTION = np.repeat([0., .5, .5, 1., 1.], 2)
TIMES = np.arange(960, 981)/100


def interaction(s, scattering):
    """Order the occupations 0, 1, 1', 2, d and the memory index last."""
    phi = acos(2*s-1)
    u = (Z+X)/sqrt(2)
    v = (Z+cos(phi)*X+sin(phi)*Y)/sqrt(2)
    basis = np.eye(5)

    def link(i, j):
        return np.outer(basis[i], basis[j])

    forward = (np.kron(link(1, 0)+link(3, 2), u)
               + np.kron(link(2, 0)+link(3, 1), v)
               + scattering*np.kron(link(4, 3), I))
    return forward+forward.conj().T


def kick_generator():
    """Poisson rate one, including the identity among the four kicks."""
    channel = np.zeros((100, 100), dtype=complex)
    for unitary in (I, 1j*X, 1j*Y, 1j*Z):
        k = np.kron(np.eye(5), unitary)
        channel += np.kron(k, k.conj())/4
    return csr_matrix(channel-np.eye(100))


def unitary_generator(s, scattering):
    h = interaction(s, scattering)
    # Row-major coordinates give vec(A rho B) = (A tensor B^T) vec(rho).
    return csr_matrix(-1j*(np.kron(h, np.eye(10))-np.kron(np.eye(10), h.T)))


def fractions(generator):
    first = expm_multiply(TIMES[0]*generator, INITIAL.ravel())
    states = expm_multiply(generator, first, start=0., stop=.2, num=21)
    states = states.reshape(-1, 10, 10)
    assert np.max(abs(states-states.conj().transpose(0, 2, 1))) < 1e-11
    assert np.linalg.eigvalsh(states).min() > -1e-11
    diag = states.diagonal(axis1=1, axis2=2)
    assert np.max(abs(diag.sum(axis=1)-1)) < 1e-11
    return diag.real @ FRACTION


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    integers = run_path(str(Path(__file__).with_name('bounds.py')))
    assert np.array_equal(TIMES, np.asarray(integers['TIMES'])/100)
    noise = kick_generator()
    checked, worst = 0, 0.
    for s in (.25, .75):
        off, on = (unitary_generator(s, scattering) for scattering in (0, 1))
        for rates in (range(11), range(75, 101)):
            lowest = 1.
            for k in rates:
                kicks = (k/100)*noise
                gain = fractions(on+kicks)-fractions(off+kicks)
                reference = np.array([v/integers['DIVISOR']
                                      for v in integers['values'](int(4*s), k)])
                assert gain.shape == reference.shape == (21,)
                err = np.max(abs(gain-reference))
                assert err < 1e-11
                worst = max(worst, err)
                checked += len(gain)
                sign = -1 if s == .25 and k <= 10 else 1
                lowest = min(lowest, np.min(sign*gain))
            print(f's={s}, r={rates[0]/100} to {rates[-1]/100}, '
                  f'minimum signed gain at nodes {lowest:.12f}')
    assert checked == 1554
    print(f'Checked {checked} gain nodes. Largest absolute difference {worst:.3g}')


if __name__ == '__main__':
    main()
