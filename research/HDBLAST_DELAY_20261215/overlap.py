"""Exact diagonalization of the two-momentum shared-boson example.

Run python3 -I -B overlap.py with NumPy. Bits are ordered
a1, a2, d, A+, A-, B+, B-, followed by the two boson occupations.
All matrices use the resonant interaction picture, with donor energy 49,
fermion energy 25 and boson energy 24. Pulse areas include the coupling.
"""
from math import pi, sqrt
import numpy as np


NF = 7
LEVELS = 4  # Include level 3 to test leakage beyond the reachable levels 0,1,2.
LABELS = (2,)*NF + (LEVELS, LEVELS)
OCC = np.array(list(np.ndindex(LABELS)))
a1, a2, donor, Ap, Am, Bp, Bm, bp, bm = OCC.T
A, B = Ap+Am, Bp+Bm
ENERGY = 49*(a1+a2+donor) + 25*(A+B) + 24*(bp+bm)
INVARIANTS = (a1+a2+A, donor+B, bp-Ap-Bp, bm-Am-Bm, ENERGY)
ACTIVE = np.flatnonzero(np.logical_and.reduce([
    x == v for x, v in zip(INVARIANTS, (2, 1, 0, 0, 147))]))
LOCAL = np.full(len(OCC), -1, dtype=int)
LOCAL[ACTIVE] = np.arange(len(ACTIVE))
TOL = 2.e-12
ERRORS = []


def check(actual, expected):
    err = float(np.max(np.abs(actual-expected)))
    ERRORS.append(err)
    if not err < TOL:
        raise AssertionError((actual, expected, err))


def ket(*values):
    k = LOCAL[np.ravel_multi_index(values, LABELS)]
    if k == -1:
        raise ValueError('State is outside the conserved sector')
    return np.eye(len(ACTIVE))[k]


def lower(j):
    parity = np.diag([1., -1.])
    diag = np.eye(1)
    for _ in range(j):
        diag = np.kron(diag, parity)
    return np.kron(np.kron(diag, [[0., 1.], [0., 0.]]), np.eye(2**(NF-1-j)))


def build():
    F = [lower(j) for j in range(NF)]
    for j, f in enumerate(F):
        for k, g in enumerate(F):
            check(f@g + g@f, 0.)
            check(f@g.T + g.T@f, (j == k)*np.eye(2**NF))
    raise_b = np.diag(np.sqrt(np.arange(1, LEVELS)), -1)
    bosons = (np.kron(raise_b, np.eye(LEVELS)), np.kron(np.eye(LEVELS), raise_b))

    def creation(source, field, side):
        # All nonzero entries of (c^dagger a) tensor b^dagger before restriction.
        f, b = F[field].T @ F[source], bosons[side]
        i, j = np.nonzero(f)
        k, l = np.nonzero(b)
        rows = (i[:, None]*len(b) + k).ravel()
        cols = (j[:, None]*len(b) + l).ravel()
        coeff = np.outer(f[i, j], b[k, l]).ravel()
        for observable in INVARIANTS:
            check(observable[rows], observable[cols])
        keep = LOCAL[cols] >= 0
        check(LOCAL[rows] >= 0, keep.astype(int))
        matrix = np.zeros((len(ACTIVE), len(ACTIVE)))
        matrix[LOCAL[rows[keep]], LOCAL[cols[keep]]] = coeff[keep]
        return matrix

    assert len(OCC) == 2048 and len(ACTIVE) == 18
    assert OCC[ACTIVE, -2:].max() == 2
    return [[creation(j, start+s, s) for s in (0, 1)]
            for j, start in enumerate((3, 3, 5))]


def hamiltonian(terms, w):
    up = sqrt(w)*terms[0] + sqrt(1-w)*terms[1]
    return up + up.T


def evolve(h, area, psi):
    values, vectors = np.linalg.eigh(h)
    out = vectors @ (np.exp(-1j*area*values)*(vectors.T @ psi))
    check(np.vdot(out, out), 1.)
    check(np.vdot(out, ENERGY[ACTIVE]*out), 147.)
    return out


def measure(psi, observable):
    return np.abs(psi)**2 @ observable[ACTIVE]


def experiment(terms, name, weight, angle):
    h1, h2 = (hamiltonian(t, .5) for t in terms[:2])
    hd = hamiltonian(terms[2], weight)
    initial = ket(1,1,1, 0,0, 0,0, 0,0)
    left = ket(0,1,1, 1,0, 0,0, 1,0)
    right = ket(0,1,1, 0,1, 0,0, 0,1)
    both = ket(0,0,1, 1,1, 0,0, 1,1)
    # The two A pathways into the same filled state have opposite CAR signs.
    check(both @ h2 @ left, 1/sqrt(2))
    check(both @ h2 @ right, -1/sqrt(2))
    p1 = evolve(h1, pi/2, initial)
    check(p1, -1j*(left+right)/sqrt(2))
    p2 = evolve(hd, angle, p1)
    phases = angle*np.sqrt([1+weight, 2-weight])
    check(np.array([left, right]) @ p2, -1j*np.cos(phases)/sqrt(2))
    check(measure(p2, B), np.mean(np.sin(phases)**2))
    p3 = evolve(h2, pi/2, p2)
    check(both @ p3, (np.cos(phases[1])-np.cos(phases[0]))/2)
    # With both A modes full, pre-existing B population is bright. The
    # last pulse swaps this component back to d and emits from 'both'.
    left3 = ket(0,0,0, 1,1, 1,0, 2,1)
    right3 = ket(0,0,0, 1,1, 0,1, 1,2)
    bright = sqrt(weight)*left3 + sqrt(1-weight)*right3
    dark = sqrt(1-weight)*left3 - sqrt(weight)*right3
    check(hd @ both, sqrt(2)*bright)
    check(hd @ dark, 0.)
    check(dark @ p3, 0.)
    p4 = evolve(hd, pi/(2*sqrt(2)), p3)
    check(dark @ p4, 0.)
    check(bright @ p4, -1j*(both @ p3))
    check(both @ p4, -1j*(bright @ p3))
    series = [measure(p, bp+bm) for p in (p1, p2, p3, p4)]
    all_three = measure(p4, (bp+bm) == 3)
    check(all_three, ((np.cos(phases[0])-np.cos(phases[1]))/2)**2)
    check(series[-1], 3-measure(p4, a1+a2+donor))
    if name == 'tuned':
        # Real population leaves d and comes back, with a relative phase.
        mid = evolve(hd, angle/8, p1)
        check(measure(mid, B), (1+np.sin(3*pi/8)**2)/2)
        check(evolve(hd, 7*angle/8, mid), p2)
        check(p2, -1j*(left-right)/sqrt(2))
        check(p3, -both)
        check(p4, 1j*bright)
        check(all_three, 1.)
    if name == 'equal-return':
        check(p2, p1)
        check(p3, p1)
        check(series[-1], 1+np.sin(pi*sqrt(3)/4)**2)
        check(all_three, 0.)
    out = np.array(series+[all_three])
    if name:
        print(f'{name:14s}', *(f'{v:.9f}' for v in out))
    return out


def main():
    terms = build()
    ret = 5*pi/sqrt(3)
    print('case            after_a1    after_d1    after_a2    after_d2    Pr(three)')
    experiment(terms, 'tuned', 23/25, ret)
    for err in (-.05, -.01, .01, .05):
        experiment(terms, f'area {err:+.0%}', 23/25, (1+err)*ret)
    experiment(terms, 'equal-area', .5, ret)
    experiment(terms, 'equal-return', .5, 4*pi/sqrt(1.5))
    # State amplitudes after d1 have harmonics 3 and 4. Subsequent gates
    # are fixed. Thus the uniform grid integrates every displayed quadratic
    # expectation (degree at most eight) exactly up to numerical roundoff.
    t = 2*pi*np.arange(128)/128
    sample = np.array([experiment(terms, None, 23/25, 5*x/sqrt(3)) for x in t])
    check(sample[:, -1], (np.cos(4*t)-np.cos(3*t))**2/4)
    check(sample[:, -1].mean(), .25)
    print(f'{"phase average":14s}', *(f'{v:.9f}' for v in sample.mean(axis=0)))
    print('Largest absolute check residual', f'{max(ERRORS):.3g}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
