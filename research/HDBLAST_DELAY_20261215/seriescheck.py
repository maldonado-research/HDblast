"""Direct Fock expansion of the count after one finite-density contact.

Run python3 -I -B seriescheck.py with NumPy. There are four donor and four
boson momenta and seven daughter-fermion momenta. No periodic identification
is used. The script compares ordinary Taylor coefficients, not derivatives.
"""
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, prod, sqrt

import numpy as np


Q = (-1, 0, 1, 2)
K = (-1, 0, 1, 2)
P = tuple(sorted({q-k for q in Q for k in K}))
N, M, L = len(Q), len(P), len(K)
PATTERNS = np.array(list(product((0, 1), repeat=N)))
TOL = 3e-11


def occupancies(indices, length):
    return tuple(indices.count(j) for j in range(length))


def basis():
    # Each creation keeps N_a+N_c and total momentum fixed, with N_b=N_c.
    # A new boson requires a donor, so level N suffices even for all donors.
    sectors = {(int(x.sum()), int(x @ Q)) for x in PATTERNS}
    states = []
    for n in range(N+1):
        for m in range(n+1):
            for donor in combinations(range(N), n-m):
                a = occupancies(donor, N)
                for daughter in combinations(range(M), m):
                    c = occupancies(daughter, M)
                    for bosons in combinations_with_replacement(range(L), m):
                        b = occupancies(bosons, L)
                        momentum = sum(z*p for z, p in zip(a+c+b, Q+P+K))
                        if (n, momentum) in sectors:
                            states.append(a+c+b)
    lookup = {s: j for j, s in enumerate(states)}
    initial = [lookup[tuple(x)+(0,)*(M+L)] for x in PATTERNS]
    edges = []
    for j, s in enumerate(states):
        for u, q in enumerate(Q):
            if not s[u]:
                continue
            for v, k in enumerate(K):
                r = N + P.index(q-k)
                if s[r]:
                    continue
                # c^dagger_p b^dagger_k a_q with all donor bits before c bits.
                # Jordan-Wigner strings cancel except for the intervening bits.
                sign = (-1)**sum(s[u+1:r])
                t = list(s)
                t[u], t[r] = 0, 1
                t[N+M+v] += 1
                assert t[N+M+v] <= N
                i = lookup[tuple(t)]
                edges.append((i, j, u, v, sign*sqrt(t[N+M+v])))
    i, j, u, v, scale = zip(*edges)
    rows, cols, a, b = (np.asarray(x) for x in (i, j, u, v))
    states = np.asarray(states)
    assert np.array_equal(states[rows] @ (Q+P+K), states[cols] @ (Q+P+K))
    return states, initial, rows, cols, a, b, np.asarray(scale)


def fock(model, h, energies):
    """Power series of the wave function for all pure starting configurations."""
    states, initial, rows, cols, u, v, scale = model
    count = states[:, N:N+M].sum(axis=1)
    assert np.array_equal(count, states[:, N+M:].sum(axis=1))
    e = states @ energies
    # Each column has its own initial eigenenergy. Removing it is a phase.
    diagonal = e[:, None]-e[initial]
    amplitude = (h[u, v]*scale)[:, None]
    start = np.zeros((len(states), len(initial)), dtype=complex)
    start[initial, np.arange(len(initial))] = 1
    psi = [start]
    for power in range(1, 8):
        old = psi[-1]
        new = diagonal*old
        np.add.at(new, rows, amplitude*old[cols])
        np.add.at(new, cols, amplitude.conj()*old[rows])
        psi.append((-1j/power)*new)
    out = []
    for power in range(8):
        prob = sum(psi[j].conj()*psi[power-j] for j in range(power+1))
        np.testing.assert_allclose(prob.imag, 0, atol=TOL)
        np.testing.assert_allclose(prob.sum(axis=0), float(power == 0), atol=TOL)
        out.append((prob.real*count[:, None]).sum(axis=0))
    return np.asarray(out).T


def prediction(f, h, energies):
    """Analytic coefficients through degree four for independent donors."""
    w = abs(h)**2
    gamma = w.sum(axis=1)
    B = f @ w
    F = np.zeros(M)
    mismatch = 0.
    for u, q in enumerate(Q):
        for v, k in enumerate(K):
            r = P.index(q-k)
            delta = energies[N+r] + energies[N+M+v] - energies[u]
            F[r] += f[u]*w[u, v]
            mismatch += f[u]*w[u, v]*delta**2
    fourth = (B @ B - F @ F - f @ (gamma**2))/3 - mismatch/12
    return np.array([0., 0., f @ gamma, 0., fourth])


def scenarios():
    # Entries are energies for donors, daughter fermions and bosons, in order.
    resonant = np.r_[np.ones(N), np.full(M, .625), np.full(L, .375)]
    common_b = np.zeros((N, L))
    common_b[:, 1] = 1
    yield 'one boson momentum', common_b, resonant
    yield 'one fermion momentum', np.eye(N), resonant
    rng = np.random.default_rng(25243579)
    for case in range(8):
        h = rng.normal(size=(N, L))/3
        if case >= 2:
            h = h + 1j*rng.normal(size=h.shape)/3
        energies = resonant if case in (0, 2) else rng.uniform(.1, 1.9, N+M+L)
        yield f'grid {case}', h, energies


def odd_witness(model):
    """A nonzero seventh derivative, computed using Python integers.

    Basis |n) = (b^dagger)^n |vacuum>, with norm squared n!. Boson creation
    has coefficient one and destruction has coefficient n. Ordered q and k
    are -1,0,1. The spectator donor at q=2 stays empty. The only detuning
    comes from adding one unit of energy to the fermion at momentum zero.
    """
    states, initial, rows, cols, u, v, scale = model
    h = np.zeros((N, L), complex)
    h[:3, :3] = [[1j, 1, 0], [1, 0, 1], [0, 1, 1]]
    idx = PATTERNS.tolist().index([0, 1, 1, 0])
    e = np.r_[np.ones(N), np.full(M, .625), np.full(L, .375)]
    e[N+P.index(0)] += 1
    count = states[:, N:N+M].sum(axis=1)
    # Each tuple is (target, real, imaginary) for the action of -iH.
    adj = [[] for _ in states]
    for i, j, a, b, sign in zip(rows, cols, u, v, np.sign(scale)):
        x, y = int(sign*h[a, b].real), int(sign*h[a, b].imag)
        if x or y:
            n = int(states[i, N+M+b])
            adj[j].append((i, y, -x))
            adj[i].append((j, -n*y, -n*x))
    for i, s in enumerate(states):
        adj[i].append((i, 0, -int(s[N+P.index(0)])))
    powers = [{initial[idx]: (1, 0)}]
    for _ in range(7):
        out = {}
        for j, (x, y) in powers[-1].items():
            for i, a, b in adj[j]:
                r, t = out.get(i, (0, 0))
                out[i] = (r+a*x-b*y, t+a*y+b*x)
        powers.append(out)
    derivatives = []
    for n in range(8):
        total = 0
        for j in range(n+1):
            for i, (x, y) in powers[j].items():
                a, b = powers[n-j].get(i, (0, 0))
                norm = prod(factorial(m) for m in states[i, -L:])
                total += comb(n, j)*norm*int(count[i])*(a*x+b*y)
        derivatives.append(total)
    assert derivatives[1::2] == [0, 0, 0, -504]
    coeff = np.array([x/factorial(j) for j, x in enumerate(derivatives)])
    for z, parity in [(h, 1), (h.conj(), -1)]:
        np.testing.assert_allclose(fock(model, z, e)[idx], coeff*parity**np.arange(8),
                                   atol=TOL, rtol=0)
    print('Integer derivatives, degrees 0 to 7', derivatives)


def main():
    model = basis()
    print('Fock states and forward edges', len(model[0]), len(model[2]))
    mixtures = [np.full(N, .5), np.array([.1, .8, .37, .95]),
                np.array([0., .7, 1., .2])]
    checks = 0
    for name, h, energies in scenarios():
        values = fock(model, h, energies)
        errors = []
        for f in [*PATTERNS, *mixtures]:
            pr = np.where(PATTERNS, f, 1-f).prod(axis=1)
            observed = pr @ values
            expected = prediction(f, h, energies)
            err = max(abs(observed[:5]-expected))
            assert err < TOL
            assert abs(observed[5]) < TOL
            if np.isrealobj(h):
                assert np.max(abs(observed[1::2])) < TOL
            errors.append(err)
            checks += 1
        if name == 'one boson momentum':
            np.testing.assert_allclose(values[-1, [2, 4]], [4., 8/3], atol=TOL, rtol=0)
        if name == 'one fermion momentum':
            np.testing.assert_allclose(values[-1, [2, 4]], [4., -16/3], atol=TOL, rtol=0)
        print(f'{name:22s} max error {max(errors):.3g}  filled t^4 {values[-1, 4]:+.9f}')
    print('coefficient comparisons through fourth order', checks)
    odd_witness(model)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
