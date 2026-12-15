"""Closed N <-> L+H thermodynamics at fixed energy and injected counts (m = 1)."""
import argparse
import csv
from math import exp, pi, isclose, asinh, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, roots_legendre, zeta

HERE = Path(__file__).resolve().parent
M = 0.01
GN, GL, GH = 640, 12, 4
HN, HR = GH * zeta(3) / pi**2, GH * pi**2 / 30
B = (4 / 7) * 10.75 * (10.75 / 106.75)**(1 / 3)
RATES = (1e-10, 1e-8, 1e-6, 1e-4)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def root(func, lo, hi):
    return brentq(func, lo, hi, xtol=1e-19, rtol=2e-14)


def pauli(C):
    """Zero-temperature filling of both Fermi gases at a common Fermi energy."""
    def number(e):
        return (GL * e**3 + GN * max(e*e - M*M, 0)**1.5) / (6*pi**2)
    e = root(lambda x: number(x) - C, 0, 2 * C**(1/3))
    p = sqrt(max(e*e - M*M, 0))
    massive = e*p*(2*p*p + M*M) - M**4 * asinh(p/M)
    return GL * e**4 / (8*pi**2) + GN * massive / (16*pi**2)


class Gas:
    def __init__(self, order):
        self.x, self.w = roots_legendre(order)
        self.star = self.lepton_mu(0)
        self.smooth = (self.fd(0, self.star, GL)[1] + HR) / HN**(4/3)
        n, u = self.fd(0, 0, GL)
        assert isclose(n/HN, 9/4, rel_tol=1e-11)
        assert isclose(u/HR, 21/8, rel_tol=1e-11)

    def fd(self, z, nu, g):
        # Integrate with t^2 = (E - mass)/T. Returns n/T^3 and rho/T^4.
        size = sqrt(max(0, nu-z) + 64)
        t = .5 * size * (1+self.x)
        e = t*t + z
        p = t * np.sqrt(t*t + 2*z)
        weights = g/(2*pi**2) * size * t*p*e * expit(nu-e) * self.w
        return weights.sum(), weights @ e

    def higgs(self, b):
        if b == 0:
            return HN, HR
        t = 4 * (1+self.x)
        e = t*t
        weights = GH/(2*pi**2) * 8 * t**5 / np.expm1(e-b) * self.w
        return weights.sum(), weights @ e

    def lepton_mu(self, b):
        target = self.higgs(b)[0]
        return root(lambda ell: self.fd(0, ell, GL)[0] - target, b-4, 0)

    def state(self, C, ell, b):
        # First impose the count at given multipliers, then read off the energy.
        ln, lr = self.fd(0, ell, GL)
        hn, hr = self.higgs(b)
        upper = (C/ln)**(1/3)
        def count(T):
            return (ln + self.fd(M/T, ell+b, GN)[0])*T**3 - C
        T = root(count, .01*upper, 1.01*upper)
        nn, nr = self.fd(M/T, ell+b, GN)
        assert isclose((nn+ln)*T**3, C, rel_tol=1e-10)
        if b < 0:
            assert isclose(ln, hn, rel_tol=1e-11)
        return T, (nr+lr+hr)*T**4, ln/(nn+ln), max(0, 1-hn/ln) if b == 0 else 0

    def solve(self, C, U):
        critT, critU, _, _ = self.state(C, self.star, 0)
        floor = pauli(C)
        assert 0 < floor < critU
        bounds = (critT/M, U/critU, floor/U)
        if U < floor:
            return (*bounds, 'below_floor', '', '', '', '', '')
        if U < critU:
            tag, b = 'soft', 0
            ell = root(lambda x: self.state(C, x, 0)[1]-U, self.star, 32)
        else:
            tag = 'smooth'
            b = root(lambda x: self.state(C, self.lepton_mu(x), x)[1]-U, -4, 0)
            ell = self.lepton_mu(b)
        T, rho, share, soft = self.state(C, ell, b)
        assert isclose(U, rho, rel_tol=1e-10)
        assert 0 < share <= 1 and 0 <= soft <= 1
        return (*bounds, tag, T/M, ell, b, share, soft)


def compare(a, b):
    for x, y in zip(a, b, strict=True):
        if isinstance(x, str):
            assert x == y, (x, y)
        else:
            assert isclose(x, float(y), rel_tol=2e-8, abs_tol=2e-11), (x, y)


def save(name, keys, rows, write):
    path = HERE / (name + '.csv')
    if write:
        with path.open('w', newline='') as f:
            w = csv.writer(f, lineterminator='\n')
            w.writerow(keys.split())
            for row in rows:
                w.writerow(x if isinstance(x, str) else format(x, '.12g') for x in row)
    for row, old in zip(rows, read(path), strict=True):
        assert list(old) == keys.split()
        compare(row, old.values())
    print('Verified', len(rows), name)


def main(source, write):
    portal = source / 'HDBLAST_PORTAL_20261215'
    seed, = [r for r in read(source / 'HDBLAST_SEQUENCE_20261215' / 'late.csv')
             if (r['case'], r['stretch'], r['start'], r['model'], r['q0']) ==
             ('0-16384', '1', '20', 'sweep', '0.333333333333')]
    W = 400 * float(seed['hidden_start'])
    Si = 400 - W
    D0 = 160 * float(seed['beta']) / (8*pi**2)
    count = 2 * D0 * Si
    gas, fine = Gas(192), Gas(320)
    compare((gas.star, gas.smooth), (fine.star, fine.smooth))
    print('ell*, smooth coefficient, comoving count', gas.star, gas.smooth, count)
    limit = count**(4/3) / D0
    yp = .75 * (6*pi**2/GL)**(1/3) * limit
    ys = gas.smooth * limit
    endpoints = []
    for r in read(portal / 'runs.csv'):
        if int(r['steps']) != 128:
            continue
        assert float(r['start']) == 20 and float(r['mu']) == M
        Y = float(r['comoving'])
        assert isclose(float(r['excess']), B*W/Y, rel_tol=1e-9)
        higgs = HN * (D0 * Y * 30 / (106.75*pi**2))**.75 / count
        endpoints.append((float(r['eta']), r['channel'], Y, yp, ys,
                          max(0, 1-(Y/yp)**.75), max(0, 1-(Y/ys)**.75),
                          (9/4)*higgs, higgs))
    assert sorted(x[:2] for x in endpoints) == sorted(
        (e, c) for e in RATES for c in ('vacuum', 'quantum', 'thermal'))
    save('threshold', 'eta channel Y Y_pauli Y_smooth min_pair_loss_pauli min_pair_loss_smooth '
         'sm_lepton_ratio sm_higgs_ratio',
         endpoints, write)

    snapshots = []
    for r in read(portal / 'history.csv'):
        if r['channel'] != 'vacuum' or float(r['n']) == 0:
            continue
        n = float(r['n'])
        a = exp(n)
        Y = B * W / float(r['excess'])
        S = Y * float(r['field'])
        C = 2 * D0 * (Si - S/a) / a**3
        U = D0 * (Y - S) / a**4
        result = gas.solve(C, U)
        compare(result, fine.solve(C, U))
        snapshots.append((float(r['eta']), n, C/M**3, U/M**4, *result))
    assert sorted(x[:2] for x in snapshots) == [(e, i/8) for e in RATES for i in range(1, 97)]
    save('equilibrium', 'eta n C_M3 U_M4 T_star_M U_over_star floor_over_U regime '
         'T_M ell b lepton_share soft_share', snapshots, write)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, default=HERE.parent)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    main(args.source, args.write)
