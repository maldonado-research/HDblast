"""Stationary coupled channels at a finite internal cutoff. See numerical.md."""
import os
from pathlib import Path
import runpy

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal, solve

BAND = runpy.run_path(str(Path(__file__).resolve().parent.parent /
                          'HDBLAST_BAND_20261215' / 'check.py'))
LENGTH, DELTA, OMEGA = 9.7, .125, 8.
CASES = [('one', .75, 0)] + [(name+'-'+label, s, ell)
                             for name, s in BAND['PHASES']
                             for ell, label in enumerate(('off', 'on'))]
BEAMS = [(k, k) for k in (1, 5, 16, 64, 256, 4096, 2**14, 2**20)]
BEAMS += [(2**14, 2**14 + offset) for offset in (-1, 1)]


def channels(n, name, s, ell):
    """Free diagonal and slab eigensystem in the exterior channel basis."""
    # Positive conserved spin label. Order 0, first, second, both, redirected.
    count = np.array([0, 1] if name == 'one' else [0, 1, 1, 2, 2])
    keep = 2*np.arange(len(count)) + count % 2
    c = BAND['interaction'](s, 0)[np.ix_(keep, keep)]
    redirect = BAND['interaction'](s, ell)[np.ix_(keep, keep)] - c
    ev, u = eigh_tridiagonal(np.r_[0., np.full(n-1, OMEGA)], np.ones(n-1))
    flip = 2*np.outer(u[0], u[0]) - np.eye(n)
    number = np.repeat(count, n)
    gain = np.tile(ev-ev[0], len(count))
    free = gain-DELTA*number
    slab = np.diag(free) + np.kron(c, flip) + np.kron(redirect, np.eye(n))
    values, modes = eigh(slab, driver='evd')
    ledger = np.column_stack((2*number, (2+DELTA)*number, gain, free))/4
    return free, values, modes, ledger


def scatter(ch, k, energy):
    """Match at both faces with waves decaying away from their origins."""
    free, values, modes, ledger = ch
    v = np.sqrt(1-free/energy+0j)
    u = np.sqrt(1-values/energy+0j)
    assert min(abs(v)) > 1e-8 and min(abs(u)) > 1e-8
    carrier = np.exp(2j*np.sqrt(k*energy)*LENGTH)
    phase = carrier*np.exp(-2j*LENGTH*np.sqrt(k/energy)*values/(1+u))
    incoming = np.eye(1, len(v))[0]
    a = (v[:, None]+u)*modes
    b = (v[:, None]-u)*modes*phase
    plus = solve(a+b, 2*incoming, assume_a='gen')
    minus = solve(a-b, 2*incoming, assume_a='gen')
    f, g = (plus+minus)/2, (plus-minus)/2
    r = modes @ (f+phase*g) - incoming
    t = modes @ (phase*f+g)
    mismatch = max(np.linalg.norm(v*(incoming-r) - modes @ (u*(f-phase*g))),
                   np.linalg.norm(v*t - modes @ (u*(phase*f-g))))
    flux = v.real * abs(np.array([r, t]))**2
    means = flux @ ledger
    prob = flux.sum(axis=1)
    residual = max(mismatch, abs(1-prob.sum()), max(abs(means @ [1,-1,1,-1])))
    kinetic = energy*((1-v.real)*(1+v.real))
    workerr = max(abs(flux @ kinetic/4 - means[:, 3]))
    if energy in (1, 5):
        assert means[:, 2].sum() == 0.
    return np.column_stack((means, prob)), residual, workerr


def pulse(ch):
    _, values, modes, ledger = ch
    state = modes @ (np.exp(-1j*LENGTH*values)*modes[0].conj())
    return abs(state)**2 @ ledger


def main():
    all_cases = {}
    mismatch = recoil = 0.
    for case in CASES:
        pair = []
        key = case[0]
        for n in (96, 160):
            ch = channels(n, *case)
            row = []
            for k, energy in BEAMS:
                res, error, kinetic = scatter(ch, k, energy)
                assert np.isfinite(res).all() and error < 1e-10 and kinetic < 1e-8
                mismatch, recoil = max(mismatch, error), max(recoil, kinetic)
                if energy == 5:
                    print(key, n, 'finite chain warning at 5, reflected', res[0, 4])
                row.append(res)
            pair.append(np.array(row))
        all_cases[key] = pair[1]
        diff = abs(pair[0]-pair[1]).max(axis=(1, 2))
        assert max(diff[i] for i, (_, energy) in enumerate(BEAMS) if energy != 5) < 1e-8
        if key == 'A-off':
            assert abs(pair[0][1, 0, 4]-pair[1][1, 0, 4]) > .002
        square = pulse(ch)
        if key != 'one':
            full, _ = BAND['means'](OMEGA, 1, 1, DELTA, case[1], case[2], LENGTH)
            assert max(abs(square-full)) < 1e-10
        for (k, energy), res in zip(BEAMS, pair[1]):
            if k >= 2**14:
                e, _, _, w = res.sum(0)[:4]
                assert abs(w-square[3]) < .00069 and abs(e-square[0]) < 23/k
                assert res[0, 4] < (3/k)**2
        print(key, 'max drift outside E=5', max(np.delete(diff, 1)))

    print('K E case  e  l  a  w  reflection  zero(p)  work(%) at p=.27')
    p = .27
    for i, (k, energy) in enumerate(BEAMS):
        if energy == 5:
            continue
        one = all_cases['one'][i, :, 3].sum()
        for key in ('A-off', 'A-on', 'B-off', 'B-on'):
            sides = all_cases[key][i]
            e, loss, a, w, _ = sides.sum(0)
            work = 100*(2*(1-p)*one+p*w)/(1+DELTA/2)
            root = 2*one/(2*one-w) if one*w < 0 else None
            if energy == 1:
                assert work <= 0 and not root
            if k >= 2**14:
                assert 0 < root < 1
                if key.endswith('on'):
                    assert (work < 0) if key == 'A-on' else (work > 0)
            print(k, energy, key, *('%.9g' % x for x in (e, loss, a, w, sides[0, 4])),
                  '-' if root is None else '%.7f' % root, '%+.6f' % work)
    print('Max matching/flux/ledger residual %.3g, kinetic discrepancy %.3g' %
          (mismatch, recoil))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
