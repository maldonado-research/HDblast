"""Independent finite-chain calculation in the original complex basis.

Each preparation is propagated in the full space of five occupations,
two spins and n+1 environment levels. This calculation uses no symmetry
reduction or analytic bath eigenvector. The finite cutoffs offer a
numerical convergence test. A separate error bound is needed at infinity.
"""
from math import sqrt
import os

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply

I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])
TOL = 3e-11


def tensor(a, b):
    return kron(a, b, format='csr')


def interaction(s, ell):
    """Occupations in order 0, first, second, both, redirected."""
    e = np.eye(5)
    first = np.outer(e[1], e[0]) + np.outer(e[3], e[2])
    second = np.outer(e[2], e[0]) + np.outer(e[3], e[1])
    scatter = np.outer(e[4], e[3])
    second_spin = s*X + sqrt(1-s*s)*Y
    v = (np.kron(first, X) + np.kron(second, second_spin)
         + ell*np.kron(scatter, I))
    return v + v.conj().T


def bath(omega, b, lam, n):
    """Diagonalize each finite conditional tridiagonal matrix directly."""
    assert n > 1 and omega > 2*abs(b)
    d = np.r_[0., np.full(n, omega)]
    tail = np.r_[0., np.full(n-1, b)]
    free = diags([tail, d, tail], [-1, 0, 1])
    link = np.zeros(n)
    link[0] = lam
    h = tensor(I, free) + tensor(Z, diags([link, link], [-1, 1]))
    ground = np.zeros((2*(n+1), 2))
    e0 = np.empty(2)
    for k, sign in enumerate((1, -1)):
        w, vec = eigh_tridiagonal(d, tail+sign*link, select='i',
                                  select_range=(0, 0))
        e0[k] = w[0]
        ground[k*(n+1):(k+1)*(n+1), k] = vec[:, 0]
    assert abs(e0[0]-e0[1]) < TOL
    assert np.linalg.norm(h@ground-ground*e0) < TOL
    return h, ground, e0


CASES = ((0., 9.7), (.125, 9.7), (1.5, 11.7))
PHASES = (('A', .75), ('B', .25))


def prepare(omega, b, lam, delta, s, ell, n):
    env, initial, e0 = bath(omega, b, lam, n)
    m = 2*(n+1)
    psi0 = np.zeros((5*m, 2), complex)
    psi0[:m] = initial
    henv = tensor(eye(5), env)
    v = tensor(interaction(s, ell), eye(n+1))
    nb = tensor(diags([0., 1., 1., 2., 2.]), eye(m))
    h0 = henv - delta*nb
    assert (h0-h0.getH()).nnz == (v-v.getH()).nnz == 0
    return psi0, e0, henv, nb, h0, v


def measure(psi, delta, e0, henv, nb, work, residuals, tol):
    """Check both preparations before taking the equal mixture."""
    residuals.append(np.linalg.norm(psi.conj().T@psi-I))
    # Each occupation keeps 2, 1, 1, 0, 0 unconverted donors respectively.
    count = np.abs(psi.reshape(5, -1, 2))**2
    donor_loss = (2+delta)*(2-np.array([2, 1, 1, 0, 0])@count.sum(axis=1))
    daughter = 2*np.sum(psi.conj()*(nb@psi), axis=0)
    absorbed = np.sum(psi.conj()*(henv@psi), axis=0)-e0
    by_spin = np.stack([daughter, donor_loss, absorbed, work])/4
    residuals.extend([np.max(abs(by_spin.imag)),
                      max(abs(work-(daughter+absorbed-donor_loss))),
                      max(abs(by_spin[:, 0]-by_spin[:, 1]))])
    assert min(absorbed.real) >= -tol
    assert max(residuals) < tol, residuals
    return by_spin.real.mean(axis=1), max(residuals)


def means(omega, b, lam, delta, s, ell, t, n=96, dense=False):
    """Return E, L, A, W divided by four, and a numerical diagnostic."""
    args = map(float, (omega, b, lam, delta, s, ell, t))
    omega, b, lam, delta, s, ell, t = args
    psi0, e0, henv, nb, h0, v = prepare(omega, b, lam, delta, s, ell, n)
    h = h0 + v
    psi = expm_multiply((-1j*t)*h, psi0)
    residuals = [max(abs(np.sum(psi.conj()*(h@psi), axis=0)-e0))]
    if dense:
        val, vec = np.linalg.eigh(h.toarray())
        other = vec @ (np.exp(-1j*t*val)[:, None]*(vec.conj().T@psi0))
        residuals.append(np.linalg.norm(other-psi))
    work = np.sum(psi0.conj()*(v@psi0)-psi.conj()*(v@psi), axis=0)
    return measure(psi, delta, e0, henv, nb, work, residuals, TOL)


def main():
    # Regression against the resonant isolated five-occupation results.
    free = ((.17991254967688375, .7592146578173653),
            (.8604805584866977, .2746275171866799))
    for (_, s), reference in zip(PHASES, free):
        for ell, energy in enumerate(reference):
            trial, _ = means(3, 1, 0, 0, s, ell, 9.7, n=12, dense=True)
            assert max(abs(trial-[energy, energy, 0, 0])) < TOL

    print('omega delta T phase scattering E/4 L/4 A/4 W/4')
    residual = convergence = 0.
    for omega in (3, 8):
        for delta, t in CASES:
            for phase, s in PHASES:
                pair = []
                for ell in (0, 1):
                    args = omega, 1, 1, delta, s, ell, t
                    _, err = means(*args, n=12, dense=True)
                    coarse, err1 = means(*args, n=64)
                    fine, err2 = means(*args, n=96)
                    residual = max(residual, err, err1, err2)
                    pair.append((coarse, fine))
                pair.append(np.subtract(pair[1], pair[0]))
                for label, (coarse, fine) in zip(('off', 'on', 'on-off'), pair):
                    convergence = max(convergence, max(abs(coarse-fine)))
                    print(omega, delta, t, phase, label,
                          *(f'{a:+.10f}' for a in fine))
    assert convergence < TOL
    print(f'max residual {residual:.3g}, max cutoff drift {convergence:.3g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
