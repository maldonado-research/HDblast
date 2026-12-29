"""Direct occupation-basis checks of the energy-conserving register."""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from math import factorial, fsum, pi, prod, sqrt
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fock import LEVEL, harmonics, integral
from vacuum_check import transform

U = 16*pi*pi
FREQ = tuple(map(int, LEVEL))
VAC = (0,)*len(FREQ)
L = .37
Z = -.29 + .23j


def vertex():
    """All monomials in the normally ordered vertex, with direct time quadrature."""
    x, w = np.polynomial.legendre.leggauss(36)
    weights = w*L/2*140*((1-x*x)/4)**3
    I = {d: weights @ np.exp(1j*d*L*(x-1)/2) for d in range(-12, 13)}
    polys = list(harmonics())
    pool = defaultdict(list)
    for ix in combinations_with_replacement(range(len(FREQ)), 4):
        t = integral(*(polys[i] for i in ix))/sqrt(prod(FREQ[i] for i in ix))
        if abs(t) < 1.e-14:
            continue
        for signs in set(tuple(sorted(zip(ix, s))) for s in product((-1, 1), repeat=4)):
            down = tuple(i for i, sign in signs if sign < 0)
            up = tuple(i for i, sign in signs if sign > 0)
            d = sum(sign*FREQ[i] for i, sign in signs)
            orders = 24//prod(factorial(k) for k in Counter(signs).values())
            pool[down].append((up, d, orders*t*I[d]/(12*U)))
    print(sum(map(len, pool.values())), "signed monomials")
    return pool


def energy(state):
    return sum(n*k for n, k in zip(FREQ, state))


def outgoing(pool, state, m, cap):
    """Apply all four ladders and shift the register at each valid vertex."""
    for down, group in pool.items():
        left = list(state)
        factor = 1
        for i in down:
            factor *= left[i]
            left[i] -= 1
        if not factor:
            continue
        for up, d, coefficient in group:
            p = m-d
            if 0 <= p <= cap:
                out = left.copy()
                amp = factor
                for i in up:
                    out[i] += 1
                    amp *= out[i]
                yield tuple(out), p, coefficient*sqrt(amp)


def shell(budget, cap, i=0):
    if i == len(FREQ):
        if budget <= cap:
            yield (), budget
        return
    for k in range(budget//FREQ[i]+1):
        for rest, m in shell(budget-k*FREQ[i], cap, i+1):
            yield (k,)+rest, m


def operator_test(pool):
    cap = 8
    states = list(shell(6, cap)) + list(shell(8, cap))
    index = {state: i for i, state in enumerate(states)}
    G = defaultdict(complex)
    for b, (state, m) in enumerate(states):
        for out, p, value in outgoing(pool, state, m, cap):
            assert energy(state)+m == energy(out)+p
            G[index[out, p], b] += value
    assert len(index) == 1105
    error = max(abs(v-G.get((j, i), 0j).conjugate()) for (i, j), v in G.items())
    assert error < 2e-16
    rows, cols = np.array(list(G)).T
    vals = np.array(list(G.values()))
    assert np.any(vals.imag != 0.)

    def evolve(x, strength):
        y = term = x
        for k in range(1, 20):
            tmp = np.zeros_like(y)
            np.add.at(tmp, rows, vals*term[cols])
            term = (-1j*strength/k)*tmp
            y = y + term
        assert np.linalg.norm(term) < 1e-20
        return y

    rng = np.random.default_rng(7)
    x = rng.normal(size=len(states))+1j*rng.normal(size=len(states))
    x /= np.linalg.norm(x)
    y = evolve(x, 1.)
    np.testing.assert_allclose(evolve(y, -1.), x, rtol=0., atol=2e-15)
    for total in (6, 8):
        use = [energy(state)+m == total for state, m in states]
        assert abs(np.linalg.norm(y[use])-np.linalg.norm(x[use])) < 2e-15
    print(len(index), "joint states, max Hermiticity defect", error)


def amplitudes(pool, z, cap):
    """Each column is the full odd output for one input register number."""
    columns = defaultdict(lambda: np.zeros(cap+1, complex))
    coeff = (1-abs(z)**2)**.25
    for k in range(0, 51, 2):
        if k:
            coeff *= z.conjugate()*sqrt((k-1)/k)
        for m in range(cap+1):
            for out, p, v in outgoing(pool, (k,)+VAC[1:], m, cap):
                if out[0] % 2:
                    columns[out, p][m] += v*coeff
    return np.array(list(columns.values()))


def formula(z, c):
    """M=3 has (2,2,3) in three orders and (3,3,3) in one."""
    def J(j):
        return L*np.exp(-1j*j*L)*transform(3, j*L)

    def get(m):
        return c[m] if m < len(c) else 0.

    total = fsum(w*abs(J(j)*get(p+2*j) + z.conjugate()*J(j-1)*get(p+2*j-2))**2
                 for j, w in ((4, 3), (5, 1)) for p in range(len(c)))
    return 2*total/(3*U**2*(1-abs(z)**2))


def main():
    pool = vertex()
    operator_test(pool)
    print("cap original flipped diagonal_mixture")
    for cap in (6, 8, 12):
        m = np.arange(cap+1)
        c = (m+1)*np.exp(1j*(.19*m+.013*m*m))
        c /= np.linalg.norm(c)
        coeff = []
        for z in (Z, -Z):
            A = amplitudes(pool, z, cap)
            H = A.conj().T @ A
            off = abs(m[:, None]-m)
            assert not np.any(H[(off != 0) & (off != 2)])
            assert not np.any(H[:6])
            for v in (c, *np.eye(cap+1)):
                np.testing.assert_allclose(np.linalg.norm(A @ v)**2, formula(z, v),
                                           rtol=4e-13, atol=1e-21)
            coeff.append((np.linalg.norm(A @ c)**2, H.diagonal().real @ abs(c)**2))
        (orig, diag), (flip, diag2) = coeff
        np.testing.assert_allclose([diag2, (orig+flip)/2], diag, rtol=1e-13)
        assert (abs(orig-flip) < 1e-19) == (cap == 6)
        t = .72
        rotated = amplitudes(pool, Z*np.exp(2j*t), cap)
        np.testing.assert_allclose(np.linalg.norm(rotated @ (c*np.exp(-1j*m*t)))**2,
                                   orig, rtol=2e-14)
        print(cap, *(f"{x:.12g}" for x in (orig, flip, diag)))


if __name__ == "__main__":
    main()
