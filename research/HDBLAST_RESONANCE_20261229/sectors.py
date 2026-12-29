"""Reproduce the count-sector bounds in projector.md. Run with python3 -IB."""
import argparse
import csv
from itertools import combinations_with_replacement
from math import asin, exp, fsum, isclose, log, pi, prod, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rates
from fock import LEVEL, vertices

EPS = .01


def coefficients(n, q, m):
    """Unnormalized moments of 1, E, E², h and Eh for each count C=2k."""
    a = n**2/2
    limit, r = (64, 3.) if max(q) < .25 else (512, 1.1)
    assert max(q)*r < 1.
    tail = exp(a @ (np.log1p(-q) - np.log1p(-r*q)) - (limit+1)*log(r))
    assert tail < 1.e-18
    k = np.arange(limit+1)
    powers = q[:, None] ** k
    powers[:, 0] = 0.
    A, b, T, U = [np.sum(v[:, None]*powers, axis=0) for v in (n, a, n**3, n**4)]

    def product(x, y):
        return np.convolve(x, y)[:limit+1]

    p = np.zeros(limit+1)
    p[0] = exp(a @ np.log1p(-q))
    for j in range(1, limit+1):
        p[j] = b[1:j+1] @ p[j-1::-1]/j
    e = product(p, T)
    ee = product(p, product(T, T) + 2*k*U)
    H = k*b + product(A, A)
    h = product(p, H)
    eh = product(p, product(T, H) + 8*product(A, k*b) + k*k*T)
    N = q/(1-q)
    E = n**3 @ N
    assert abs(fsum(p)-1) < 1.e-13
    assert isclose(2*k @ p, n**2 @ N, rel_tol=1.e-12)
    assert isclose(fsum(e), E, rel_tol=1.e-12)
    assert isclose(fsum(ee)-E**2, 2*n**4 @ (N*(1+N)), rel_tol=1.e-11)
    assert isclose(h[1], p[1], rel_tol=1.e-13)
    assert isclose(fsum(h), m['mean'], rel_tol=1.e-12)
    assert isclose(fsum(eh)-E*m['mean'], m['cov_E'], rel_tol=1.e-11)
    assert isclose(2*k @ h-(2*k @ p)*m['mean'], m['cov_C'], rel_tol=1.e-11)
    return k, p, e, ee, h, eh, tail


def project(z, m):
    q = abs(z)**2
    n = np.arange(1., len(z)+1.)
    k, p, e, ee, h, eh, tail = coefficients(n, q, m)
    # Frozen singlets for E-C = 0 or 2. Remove all C = 0,2 separately.
    g = np.ones(len(k))
    g[1:] = np.cumprod(q[0]*(1-.5/k[1:]))
    f2 = p[0]*(2*q[1])*g[1:-1]
    f = p[0]*g[2:] + f2
    C = 2*k[2:]
    K = C*(C-1)/2
    w = p[2:]-f
    assert min(w) > 0.
    fixed_energy = C*f + 2*f2
    h0 = h[2:] - K*f
    assert np.all((0 < h0) & (h0 < K*w))
    e0 = e[2:] - fixed_energy
    ee0 = ee[2:] - C*C*f - (4*C+4)*f2
    eh0 = eh[2:] - K*fixed_energy
    varE = ee0-e0**2/w
    cov = eh0-h0*e0/w
    assert min(varE) > 0.
    # Orthogonal projection of h psi onto psi_k, (E-Ebar_k) psi_k.
    # Include the full second moment in the tail. It only weakens the bound.
    fixed_norm2 = p[1] + fsum(K*K*f)
    residual = m['var'] + m['mean']**2 - fixed_norm2 - fsum(h0**2/w + cov**2/varE)
    assert m['odd'] <= residual <= m['reduced']
    return p, w, K, residual, tail


def width_time(w, K, target):
    def bound(s):
        return w @ np.sin(np.minimum(s*K, pi)/2)**2

    lo, hi = 0., pi/min(K)
    assert bound(hi) >= target
    for _ in range(52):
        mid = (lo+hi)/2
        if bound(mid) < target:
            lo = mid
        else:
            hi = mid
    assert abs(bound(lo)-target) < 2.e-11
    return lo*rates.unit


def rows():
    counts = rates.rows(rates.prev/'counts.csv')
    for grid, src, case, r, eta, z in rates.histories():
        _, beta, thermal = rates.thermal(z)
        m = rates.moments(z)
        p, w, K, residual, tail = project(z, m)
        if grid == rates.ref:
            ref, = [row for row in counts if row['source'] == src and float(row['factor']) == r]
            for v, field in [(p[0], 'P_empty'), (p[1], 'P_one_pair'), (beta, 'beta_Planck')]:
                assert isclose(v, float(ref[field]), rel_tol=1.e-10)
        active = fsum(w)
        assert active > thermal
        target = thermal - EPS - tail
        width = width_time(w, K, target)
        speed = sqrt(residual/active)
        time = rates.unit*asin(sqrt(target/active))/speed
        ceiling = tail + active*np.sin(min(pi/2, eta*speed/rates.unit))**2
        assert time >= width and ceiling < thermal - EPS
        yield dict(grid=grid, src=src, case=case, r=r, eta=eta, beta=beta, thermal_odd=thermal,
                   vacuum=p[0], one_pair=p[1], odd_ceiling=active+tail, mean_h=m['mean'],
                   tail_bound=tail, lambda_deta_width=width, residual=residual,
                   unit_ceiling=ceiling, lambda_deta=time, lambda_necessary=time/eta)


def check_pair_kernel():
    # Coefficient of each SU(2) character by explicit tensor product rules.
    for s in range(2, 65):
        for cutoff in (s-1, (s+1)//2):
            mult = np.zeros(s, dtype=int)
            for n in range(1, s):
                m = s-n
                if max(n, m) <= cutoff:
                    mult[abs(n-m)+1:s:2] += 1
            wanted = list(range(s-1, 0, -2))
            assert all(mult[j] == (min(j, 2*cutoff-s+1) if j in wanted else 0)
                       for j in range(s))


def check_fock():
    """Contract the five moments directly on even Fock vectors at M=3."""
    n = np.arange(1., 4.)
    z = np.array([.25+.1j, .2j, -.12])
    p0 = prod((1-abs(z)**2)**(n**2/2))
    fields = coefficients(n, abs(z)**2, rates.moments(z))[1:6]
    terms = vertices()
    for k in range(1, 5):
        amplitudes = {}
        for pairs in combinations_with_replacement(range(len(LEVEL)), k):
            c = tuple(2*np.bincount(pairs, minlength=len(LEVEL)))
            amplitudes[c] = sqrt(p0)*prod(sqrt((r-1)/r)*z[level-1].conjugate()
                                          for m, level in zip(c, LEVEL)
                                          for r in range(2, m+1, 2))
        direct = np.zeros(5, complex)
        for c, amp in amplitudes.items():
            E = LEVEL @ c
            v = 0j
            for i, j, a, b, weight in terms:
                if not c[b] or c[a] <= int(a == b):
                    continue
                dest = list(c)
                dest[b] -= 1
                dest[a] -= 1
                dest[j] += 1
                dest[i] += 1
                norm = c[b]*(c[a]-int(a == b))*dest[i]*(dest[j]-int(i == j))
                v += amplitudes.get(tuple(dest), 0j).conjugate()*weight*sqrt(norm)*amp
            p = abs(amp)**2
            direct += (p, p*E, p*E**2, v, v*E)
        np.testing.assert_allclose(direct, [field[k] for field in fields],
                                   rtol=1.e-12, atol=1.e-13)


def main():
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    check_pair_kernel()
    check_fock()
    out = list(rows())
    assert len(out) == len({(v['grid'], v['src'], v['case']) for v in out}) == 32
    path = HERE/'sectors.csv'
    if args.write:
        with path.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=out[0], lineterminator='\n')
            writer.writeheader()
            writer.writerows(out)
    for actual, stored in zip(out, rates.rows(path), strict=True):
        assert actual.keys() == stored.keys()
        for key, value in actual.items():
            assert (value == stored[key] if isinstance(value, str) else
                    isclose(value, float(stored[key]), rel_tol=2.e-10)), (key, value, stored[key])
    print('Verified pair multiplicities, count weights and both bounds for 32 runs.')


if __name__ == '__main__':
    main()
