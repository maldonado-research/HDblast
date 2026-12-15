"""Finite-chain cross-check of the internal current. See absorber.md."""
import os
from pathlib import Path
import runpy

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.integrate import romb
from scipy.linalg import eigh_tridiagonal, expm, norm, solve, sqrtm

SLAB = runpy.run_path(str(Path(__file__).resolve().parent.parent /
                          'HDBLAST_SLAB_20261215' / 'scatter.py'))
BAND = SLAB['BAND']
E = K = 5.
LENGTH = 9.7
START = 24
BONDS = [12, 23, 24]
XMAX = 12.


def velocity(b):
    """Rotate the root cut away from both open and closed channels."""
    return np.exp(1j*np.pi/4)*sqrtm(-1j*(np.eye(len(b))-b/E))


def fields(step, vec, nsteps):
    """Propagate from the reference face in the decaying direction."""
    ans = np.empty((len(vec), nsteps+1), complex, order='F')
    ans[:, 0] = vec
    for j in range(nsteps):
        ans[:, j+1] = step @ ans[:, j]
    return ans


def absorb(n, strength, name, s, ell, nsteps=512):
    """Return spatial fluxes, three bond currents, sink and matching error."""
    # The redirected state decouples when redirection is off.
    counts = np.array([0, 1] if name == 'one' else
                      [0, 1, 1, 2] if ell == 0 else [0, 1, 1, 2, 2])
    m = len(counts)
    keep = 2*np.arange(m) + counts % 2
    c = BAND['interaction'](s, 0)[np.ix_(keep, keep)]
    redir = BAND['interaction'](s, ell)[np.ix_(keep, keep)] - c

    # Project the absorber onto the free chain's excited subspace.
    vals, bath = eigh_tridiagonal(np.r_[0., np.full(n-1, 8.)], np.ones(n-1))
    vals -= vals[0]
    w = strength * (np.maximum(0., np.arange(n)-START)/(n-1-START))**4
    h = np.diag(vals + 0j)
    h[1:, 1:] -= 1j*bath[:, 1:].T @ (w[:, None]*bath[:, 1:])
    v = np.array([velocity(h-.125*j*np.eye(n)) for j in range(3)])
    speeds = np.sqrt(1.+.125*np.arange(3)/E)
    assert max(abs(v[:, 0, 0]-speeds)) < 1e-12
    flip = 2*np.outer(bath[0], bath[0]) - np.eye(n)
    slab = (np.kron(np.eye(m), h) + np.kron(c, flip) +
            np.kron(redir-.125*np.diag(counts), np.eye(n)))
    u = velocity(slab)
    scale = 2*np.sqrt(K*E)
    step = expm(1j*scale*LENGTH/nsteps*u)
    phase = np.linalg.matrix_power(step, nsteps)

    def vdot(x):
        return (v[counts] @ x.reshape(m, n, -1)).reshape(x.shape)

    # Solve the two face equations in a common basis with matrix velocities.
    a = u.copy()
    for j, count in enumerate(counts):
        sl = slice(n*j, n*(j+1))
        a[sl, sl] += v[count]
    b = vdot(phase) - u @ phase
    inc = np.eye(1, m*n)[0]
    plus = solve(a+b, 2*inc, assume_a='gen')
    minus = solve(a-b, 2*inc, assume_a='gen')
    f, g = (plus+minus)/2, (plus-minus)/2
    r, t = f + phase @ g - inc, phase @ f + g
    mismatch = max(norm(vdot(inc-r) - u @ (f-phase @ g)),
                   norm(vdot(t) - u @ (phase @ f-g)))
    prob = abs(np.array([r[::n], t[::n]]))**2 @ speeds[counts]

    def observe(amps, length):
        data = amps.reshape(m, n, nsteps+1)
        states = bath[:, 1:] @ data[:, 1:]
        sink = 2*w @ np.sum(abs(states)**2, axis=0)
        states += bath[:, 0, None]*data[:, :1]
        link = states[:, BONDS].conj()*states[:, np.array(BONDS)+1]
        current = -2*link.imag.sum(axis=0)
        return romb(np.vstack((current, sink)), dx=length/nsteps)/np.sqrt(E/K)

    interior = fields(step, f, nsteps) + fields(step, g, nsteps)[:, ::-1]
    out = observe(interior, LENGTH)
    # Include both exterior evanescent tails. The incoming wave is on the left.
    steps = [expm(1j*scale*XMAX/nsteps*vk) for vk in v]
    for left, vec in ((True, r), (False, t)):
        amps = np.vstack([fields(steps[j], aa, nsteps)
                          for j, aa in zip(counts, vec.reshape(m, n))])
        if left:
            amps[0] += np.exp(-1j*scale*np.linspace(0, XMAX, nsteps+1))
        out += observe(amps, XMAX)
    return prob, out, mismatch


def main():
    case = ('A-off', .75, 0)
    closed, flux, err = absorb(96, 0., *case)
    reference, _, _ = SLAB['scatter'](SLAB['channels'](96, *case), K, E)
    assert max(abs(closed-reference[:, 4])) < 1e-10
    assert max(abs(flux)) < 1e-10 and err < 1e-10
    print('A-off without absorber, 96 levels, reflection %.12f' % closed[0])

    print('case n strength  R  T  1-R-T  J12  J23  J24  sink')
    estimates = {}
    matching = imbalance = drift = 0.
    for case in SLAB['CASES']:
        rows = []
        for n, strength in ((160, .35), (224, .32)):
            sides, flux, err = absorb(n, strength, *case)
            missing = 1.-sum(sides)
            assert np.isfinite(flux).all() and np.isfinite(sides).all()
            assert max(abs(flux-missing)) < 1e-10 and err < 1e-10
            if case[0] == 'one':
                assert abs(missing) < 1e-10
            else:
                assert missing > .0005
            matching = max(matching, err)
            imbalance = max(imbalance, max(abs(flux-missing)))
            rows.append(np.r_[sides, missing, flux])
            print(case[0], n, strength, *('%.12f' % x for x in rows[-1]))
        if case[0] != 'one':
            estimates[case[1:]] = rows[-1][:3]
        drift = max(drift, max(abs(rows[1]-rows[0])))
    assert drift < 1e-6
    print('Max matching error %.3g, flux imbalance %.3g, profile change %.3g' %
          (matching, imbalance, drift))
    return estimates


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
