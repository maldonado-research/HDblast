"""Angle schedules for three reusable fermion modes. See exposure.md."""
from fractions import Fraction as F
from pathlib import Path
import runpy

import numpy as np

study = runpy.run_path(str(Path(__file__).with_name('returntest.py')))
theta = np.pi/64
M = np.array([int(i).bit_count() for i in range(8)])
occupied = np.arange(8) >= 4
ell = np.diag(np.ones(4), 4)


def analytic_checks():
    # Columns e, R e, R^2 e for the signed Grover example.
    a, b, c, d = F(2,3), F(-8,9), F(-2,3), F(-4,9)
    assert a*d-b*c == -F(8,9)
    t = (F('3.14160')/64)**2
    assert 2*207*t < 1
    assert 200*t < F(".482")

    def exp_up(x):
        term = total = F(1)
        for i in range(1, 21):
            term *= x/i
            total += term
        return total+term*x/(21-x)

    for f, cap in [(F(1), '.624'), (F(1,2), '.275')]:
        assert exp_up(f*201*t)-1 < F(cap)
    # Lower bound on residual trace distance multiplier for D=3.
    assert exp_up(6*201*t/(1-6*t)) < F(1)/F('.052')


def maps(angle, f):
    """Kraus matrices on slot space, with m fixed by the occupancy."""
    n = occupied
    lo = angle*np.sqrt(M)
    hi = angle*np.sqrt(M+1)
    return (np.sqrt(1-f)*np.diag(np.where(n, np.cos(lo), 1.)),
            np.sqrt(1-f)*ell*np.sin(lo),
            np.sqrt(f)*np.diag(np.where(n, 1., np.cos(hi))),
            np.sqrt(f)*ell.T*np.sin(hi))


def evolve(v, f, p, count=1000):
    rho = np.diag([1.]+[0.]*7)
    for t in range(count):
        angle = theta*(1+t/100)**(-p)
        terms = maps(angle, f)
        rho = v @ sum(a @ rho @ a.T for a in terms) @ v.T
    assert np.linalg.eigvalsh(rho).min() > -1e-12
    assert abs(np.trace(rho)-1) < 1e-11
    return np.diag(rho) @ M


def commutators(v):
    """Stack the three-step commutators at f=.5 in row-major order."""
    g = np.kron(v.T, v.T)
    j = ell*np.sqrt(M/2)
    eye = np.eye(len(M))
    a = np.vstack([(np.kron(u, eye)-np.kron(eye, u.T)) @ np.linalg.matrix_power(g,k)
                   for k in (1,2,3) for u in (j,j.T)])
    gram = a.T @ a
    eig = np.linalg.eigvalsh(gram)
    # Test the first-order contraction formula on the entire operator space.
    t = 1.e-6
    c = sum(np.kron(u.T,u.T) for u in maps(np.sqrt(t), .5))
    block = np.linalg.matrix_power(c @ g,3)
    assert np.linalg.norm((np.eye(64)-block.T @ block)/t-gram,2) < .001
    return eig


def main():
    analytic_checks()
    signed = {0.5: [.9150338477,.5080204380,.2789837721,.1659946324,.1090543319],
              1.: [2.0832616169,1.1309364215,.5986791874,.3475008651,.2250504705]}
    for name, r in [('G', study['G']), ('SG', study['SG'])]:
        v = study['exterior'](r)
        eig = commutators(v)
        assert (eig < 1e-9).sum() == (2 if name == 'G' else 1)
        print(name, 'smallest eigenvalues', eig[:4])
        for f in (.5, 1.):
            a = study['channel'](study['collision'](), f, r, 'coherent')
            ref = study['evaluate'](a, f, name=='G')[0, 0]
            ys = [evolve(v, f, p) for p in (0, .25, .5, .75, 1.)]
            assert abs(ys[0]-ref) < 1.e-10
            if name == 'SG':
                np.testing.assert_allclose(ys, signed[f], atol=1.e-9, rtol=0)
            assert ys[3] < (.624 if f == 1. else .275)
            print(name, 'f', f, 'means at step 1000 for p=0, .25, .5, .75, 1',
                  *(f'{x:.10f}' for x in ys))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
