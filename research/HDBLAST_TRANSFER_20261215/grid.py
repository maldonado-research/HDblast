"""One-dimensional finite grid with resonant channels and measured pulse work."""
import os
# Small matrix-vector products should not start a BLAS thread pool.
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

from math import hypot, pi, sin, sqrt
from functools import lru_cache

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csr_matrix

M = 8
Q = 3
P0 = 2*pi/M
A, B, C, D = range(4)


def plateau(r, j):
    return min(1., max(0., 2-abs(j)/(M*r)))


def narrow(j):
    return 4*max(0., 1-4*abs(j)/M)


def wide(j):
    return plateau(.75, j)


@lru_cache
def graph(case, q0=Q):
    """Enumerate the connected component with one fermion of each flavor.

    Each flavor is (species of fermion, fermion momentum, boson momentum).
    The fermions always have flavor order 1 then 2. Each vertex has sign
    + in this basis, including d1^dagger d2^dagger c2 c1 and the reverse.
    """
    bw, cw = (narrow, wide) if case == 'B' else (wide, narrow)
    start = ((A, q0, None), (A, -q0, None))
    states = [start]
    indices = {start: 0}
    edges = [[], []]
    modes = range(-4*M, 4*M)

    def add(i, target, strength, kind):
        if not strength:
            return
        if target not in indices:
            indices[target] = len(states)
            states.append(target)
        edges[kind].append((i, indices[target], strength))

    for i, pair in enumerate(states):
        assert sum(p+(k or 0) for _, p, k in pair) == 0
        assert (pair[0][0] == D) == (pair[1][0] == D)
        for j, (species, p, k) in enumerate(pair):
            assert (species == A) == (k is None)
            target = list(pair)
            if species == A:
                for b in modes:
                    target[j] = (C, p-b, b)
                    add(i, tuple(target), sqrt(plateau(.5, p)*bw(b)*cw(p-b)/M), 0)
            if species == C:
                target[j] = (A, p+k, None)
                add(i, tuple(target), sqrt(plateau(.5, p+k)*bw(k)*cw(p)/M), 0)
        (a, p, k), (b, r, ell) = pair
        if a == b == C:
            for u in modes:
                v = p+r-u
                h = sqrt(wide(p)*wide(r)*narrow(u)*plateau(1.75, v))/M
                add(i, ((D, u, k), (D, v, ell)), h, 1)
        if a == b == D:
            for u in modes:
                v = p+r-u
                h = sqrt(wide(u)*wide(v)*narrow(p)*plateau(1.75, r))/M
                add(i, ((C, u, k), (C, v, ell)), h, 1)

    def matrix(triples):
        i, j, value = zip(*triples)
        h = csr_matrix((value, (j, i)), shape=(len(states), len(states)))
        assert h.nnz == len(triples) and (h-h.T).nnz == 0
        return h

    return states, matrix(edges[0]), matrix(edges[1])


@lru_cache
def measurements(case, mass, q0=Q):
    states, cubic, scatter = graph(case, q0)
    ea = mass+hypot(mass, P0*q0)
    parent = sqrt(2*mass*ea)
    counts, energy = np.zeros((2, 4, len(states)))
    for i, pair in enumerate(states):
        for species, p, k in pair:
            counts[species, i] += 1
            energy[species, i] += hypot(parent if species == A else mass, p*P0)
            if k is not None:
                counts[B, i] += 1
                energy[B, i] += hypot(mass, k*P0)
    assert np.all(counts[B] == counts[C]+counts[D])
    assert np.all(counts[A]+counts[B] == 2)
    delta = energy.sum(axis=0)-2*ea
    first = delta[cubic.getrow(0).indices]
    assert len(first) == 6 and np.sum(abs(first) < 1e-12) >= 2
    assert max(first) > 1e-6
    return energy, counts, delta


def run(case, mass, duration, strength, tol=1e-10, q0=Q):
    states, cubic, scatter = graph(case, q0)
    energy, counts, delta = measurements(case, mass, q0)
    state = np.zeros(len(states)+2, dtype=complex)
    state[0] = 1.
    sc = strength*scatter
    if not strength:
        sc.eliminate_zeros()

    def ode(r, x):
        psi = x[:-2]
        cp, sp = cubic @ psi, sc @ psi
        out = np.empty_like(x)
        out[:-2] = -1j*duration*(delta*psi+sin(pi*r)**2*(cp+sp))
        out[-2] = pi*sin(2*pi*r)*np.vdot(psi, cp).real
        out[-1] = pi*sin(2*pi*r)*np.vdot(psi, sp).real
        return out

    sol = solve_ivp(ode, (0., 1.), state, method='DOP853', t_eval=[1.],
                    rtol=tol, atol=tol*1e-3)
    assert sol.success
    x = sol.y[:, -1]
    prob = abs(x[:-2])**2
    wc, ws = x[-2:].real
    ea, eb, ec, ed = energy @ prob
    _, nb, _, nd = counts @ prob
    return np.array([nb, nd, ea, eb, ec, ed, eb+ec+ed, wc, ws, wc+ws,
                     prob.sum()-1, delta@prob-wc-ws]), x[:-2]


def average(t, radius, order):
    """Uniform duration average of the two B runs, for numerical comparison."""
    nodes, weights = np.polynomial.legendre.leggauss(order)
    return sum(w*np.array([run('B', 1., t+radius*z, lam)[0][:10] for lam in (0, 1)])/2
               for z, w in zip(nodes, weights))


def main():
    print('case T lambda N N_d E_a E_b E_c E_d E_out W_cubic W_scatter W')
    residuals = np.zeros(4)
    for case, t in (('B', 5), ('B', 15), ('F', 5)):
        states, cubic, scatter = graph(case)
        assert (len(states), cubic.nnz, scatter.nnz) == (
            (331, 720, 1194) if case == 'B' else (6127, 3000, 29010))
        observables = []
        for lam in (0, 1):
            coarse, a = run(case, 1., t, lam, 1e-9)
            result, b = run(case, 1., t, lam, 1e-12)
            errors = [max(abs(coarse-result)), np.linalg.norm(a-b),
                      abs(result[10]), abs(result[11])]
            residuals = np.maximum(residuals, errors)
            print(case, t, lam, ' '.join(f'{x:.10f}' for x in result[:10]))
            observables.append(result[:10])
        x, y = observables
        assert x[1] == x[5] == x[8] == 0 and y[1] > 0
        assert y[0] > x[0]
        if case == 'B' and t == 5:
            reference = x
            assert y[6] < x[6]
        elif case == 'F':
            assert max(abs(reference-x[[0,1,2,4,3,5,6,7,8,9]])) < 1e-9 and y[6] > x[6]
        else:
            assert y[6] > x[6] and y[9] < 0 < x[9]
    print('Max changes in output/wave, norm and work residuals', residuals)
    assert np.all(residuals < [1e-7, 1e-7, 1e-9, 1e-9])
    print('Uniform duration averages (B): center radius delta_N delta_E_out W0 W1 discrepancy')
    for center, radius in ((5, .1), (15, .5)):
        coarse = average(center, radius, 6)
        fine = average(center, radius, 12)
        err = np.max(abs(coarse-fine))
        x, y = fine
        print(center, radius, *(f'{z:.10g}' for z in (y[0]-x[0], y[6]-x[6], x[9], y[9], err)))
        assert err < 1e-7 and y[0] > x[0]
        if center == 5:
            assert y[6] < x[6]
        else:
            assert y[6] > x[6] and y[9] < 0 < x[9]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
