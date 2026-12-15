"""Three returning fermion modes and one shared oscillator. See returntest.md.

Use python3 -I -B returntest.py. The three equal-energy modes are rotated
after each exchange. No outgoing mode is supplied. The next donor is fresh.
Boson number equals slot number, so each slot bit string fixes the boson ket.
"""
from math import comb
import numpy as np

D = 3
N = 2**D
THETA = np.pi/64
STEPS = (1000, 10000, 100000)
BITS = np.array(list(np.ndindex((2,)*D)))
M = BITS.sum(axis=1)
BLOCK = np.flatnonzero((M[:, None] == M).ravel())
DIAG = np.arange(N)*(N+1)
G = 2*np.ones((D, D))/3 - np.eye(D)
SG = np.diag([1., 1., -1.]) @ G
CYCLE = np.roll(np.eye(D), 1, axis=0)
BRIGHT = np.array([[1., 0.], [0., 1.], [0., 1.]])/np.sqrt([1., 2.])


def check(x, y, tol=2e-12):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0.)


def lower(n, j):
    """Jordan-Wigner annihilator, mode zero is the most significant bit."""
    op = np.eye(1)
    for k in range(n):
        a = (np.diag([1., -1.]) if k < j else
             np.array([[0., 1.], [0., 0.]]) if k == j else np.eye(2))
        op = np.kron(op, a)
    return op


def collision():
    """Order boson, donor, coupled slot, two further slots."""
    a, ell = lower(D+1, 0), lower(D+1, 1)
    bdag = np.diag(np.sqrt(np.arange(1, D+1)), -1)
    up = np.kron(bdag, a @ ell.T)
    V = up + up.T
    active = np.tile(M, 2)*2*N + np.arange(2*N)
    outside = np.setdiff1d(np.arange(len(V)), active)
    check(V[np.ix_(outside, active)], 0)
    vals, vecs = np.linalg.eigh(V[np.ix_(active, active)])
    gate = (vecs*np.exp(-1j*THETA*vals)) @ vecs.T
    check(gate.conj().T @ gate, np.eye(2*N))
    # The sign of a ell^dagger in this bit order gives +i on both swaps.
    expected = np.eye(2*N, dtype=complex)
    for j in np.flatnonzero(BITS[:, 0] == 0):
        pair = [N+j, N//2+j]
        angle = THETA*np.sqrt(1+M[j])
        expected[np.ix_(pair, pair)] = [[np.cos(angle), 1j*np.sin(angle)],
                                         [1j*np.sin(angle), np.cos(angle)]]
    check(gate, expected)
    return gate.reshape(2, N, 2, N)


def exterior(r):
    """Exterior powers on all number sectors, including the vacuum."""
    incoming = np.array(list(np.ndindex((2,)*r.shape[1])))
    out = np.zeros((N, len(incoming)))
    for i, occ in enumerate(BITS):
        for j, src in enumerate(incoming):
            if M[i] == src.sum():
                out[i, j] = np.linalg.det(r[np.ix_(occ == 1, src == 1)])
    check(out.T @ out, np.eye(len(incoming)))
    return out


def channel(gate, f, r, kind):
    """Trace out the donor after the collision and rotate all three modes."""
    u = exterior(r)
    full = np.zeros((N*N, N*N), complex)
    for i, weight in enumerate((1-f, f)):
        for j in range(2):
            k = u @ gate[j, :, i, :]
            full += weight * np.kron(k, k.conj())
    if kind == 'dephased':
        full[np.setdiff1d(np.arange(N*N), DIAG)] = 0
    if kind == 'uniform':
        # The channel for random phases followed by a uniform permutation.
        full[np.setdiff1d(np.arange(N*N), DIAG)] = 0
        for m in range(D+1):
            inds = DIAG[M == m]
            full[inds] = full[inds].mean(axis=0)
    check(full[DIAG].sum(axis=0), np.eye(N).ravel())
    check(full[np.ix_(np.setdiff1d(np.arange(N*N), BLOCK), BLOCK)], 0)
    if f == .5:
        check(full @ np.eye(N).ravel(), np.eye(N).ravel())
    return full[np.ix_(BLOCK, BLOCK)]


def uniform_law(f):
    """Independent boson count chain after full mixing of the slots."""
    law = np.eye(D+1)
    for m in range(D+1):
        for n, rate in [(m+1, f*(D-m)/D), (m-1, (1-f)*m/D)]:
            if rate:
                p = rate*np.sin(THETA*np.sqrt(max(m, n)))**2
                law[n, m] += p
                law[m, m] -= p
    return law


def evaluate(t, f, dark=False, uniform=False):
    d = D-int(dark)
    basis = exterior(BRIGHT) if dark else np.eye(N)
    weights = np.array([f**sum(a)*(1-f)**(d-sum(a))
                        for a in np.ndindex((2,)*d)])
    rho_star = (basis*weights) @ basis.T
    target = np.array([comb(d, m)*f**m*(1-f)**(d-m) if m <= d else 0.
                       for m in range(D+1)])
    stationary = rho_star.ravel()[BLOCK]
    check(t @ stationary, stationary)
    out = []
    for n in STEPS:
        rho = np.zeros((N, N), complex)
        rho.ravel()[BLOCK] = np.linalg.matrix_power(t, n)[:, 0]
        check(np.trace(rho), 1, 2e-9)
        check(rho, rho.conj().T, 2e-9)
        assert np.linalg.eigvalsh(rho).min() >= -2e-9
        if dark:
            check(rho, basis @ basis.T @ rho, 2e-9)
        p = np.bincount(M, weights=np.diag(rho).real)
        if uniform:
            check(p, np.linalg.matrix_power(uniform_law(f), n)[:, 0], 2e-9)
        out.append((np.arange(D+1) @ p, .5*abs(p-target).sum()))
    return np.array(out)


def main():
    check(G**2, SG**2)
    check(exterior(G)**2, exterior(SG)**2)
    dark = np.array([0., 1., -1.])/np.sqrt(2)
    check(G @ dark, -dark)
    for r, d in [(G, 2), (SG, 3), (CYCLE, 3)]:
        orbit = np.stack([np.linalg.matrix_power(r, j)[:, 0] for j in range(3)])
        assert np.linalg.matrix_rank(orbit) == d
        if r is SG:
            check(np.linalg.det(orbit), -8/9)
    gate = collision()
    print('f rotation channel bright mean_1000 mean_10000 mean_100000 TV_1000 TV_10000 TV_100000')
    for f in (.5, 1.):
        dephased = channel(gate, f, G, 'dephased')
        signed = channel(gate, f, SG, 'dephased')
        diag = np.flatnonzero(np.isin(BLOCK, DIAG))
        check(dephased[:, diag], signed[:, diag])
        for name, r, kind in [('G', G, 'coherent'), ('SG', SG, 'coherent'),
                              ('cycle', CYCLE, 'coherent'), ('G', G, 'dephased'),
                              ('SG', SG, 'dephased'), ('all', G, 'uniform')]:
            t = channel(gate, f, r, kind)
            dark_mode = name == 'G' and kind == 'coherent'
            result = evaluate(t, f, dark_mode, kind == 'uniform')
            assert result[-1, 1] < 2e-9
            check(result[-1, 0], (D-int(dark_mode))*f, 2e-9)
            print(f, name, kind, D-int(dark_mode), *(f'{x:.11g}' for x in result.T.ravel()))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
