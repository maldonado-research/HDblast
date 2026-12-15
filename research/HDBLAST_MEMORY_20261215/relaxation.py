"""Spectral diagnostics for the aligned and internally reset label models."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

from pathlib import Path
from runpy import run_path
from math import sqrt
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components, laplacian
from scipy.sparse.linalg import expm_multiply

GRID = Path(__file__).resolve().parents[1] / "HDBLAST_TRANSFER_20261215" / "grid.py"
G = run_path(str(GRID))
_, cubic, scatter = G["graph"]("B")
energy, counts, delta = G["measurements"]("B", 1.)
T = 31/8


def graph(n, sc):
    amplitude = cubic + scatter if sc else cubic
    tags = connected_components(amplitude, directed=False)[1]
    keep = np.flatnonzero(tags == tags[0])
    assert keep[0] == 0 and len(keep) == (331 if sc else 16)
    a = amplitude.toarray()[np.ix_(keep, keep)]
    rates = 2*a**2/(1+4*a**2)
    size = n*((20-delta[keep])/20)**2
    d = np.rint(size).astype(int)
    assert np.max(abs(d-size)) < .5 - 1e-10 and min(d) > 0 and d[0] == n
    obs = np.array([counts[1, keep], energy[1:, keep].sum(axis=0)])
    return rates, d, obs


def layers(rates, d):
    """Compress repeated identical label layers with Euclidean isometries."""
    L, U, W = [], [], []
    low, gap = 0, np.inf
    for high in np.unique(d):
        idx = np.flatnonzero(d >= high)
        m = len(idx)
        rows = np.arange(m)
        edge = rates[np.ix_(idx, idx)]
        block = laplacian(edge)
        size, tag = connected_components(edge, directed=False)
        ev = np.linalg.eigvalsh(block)
        assert np.max(abs(ev[:size])) < 1e-11
        if m > size:
            gap = min(gap, ev[size])
        L.append(sparse.csr_matrix(block))
        U.append(sparse.csr_matrix((np.sqrt((high-low)/d[idx]), (rows, idx)),
                                   shape=(m, len(d))))
        W.append(sparse.csr_matrix((1/np.sqrt(np.bincount(tag)[tag]), (rows, tag)),
                                   shape=(m, size)))
        low = high
    return (sparse.block_diag(L, format="csr"), sparse.vstack(U, format="csr"),
            sparse.block_diag(W, format="csr"), gap)


def gram(C, A, x, Y):
    """L2 energy in A exp(-Ct) on the centered subspace."""
    eig, basis = np.linalg.eigh(C)
    assert abs(eig[0]) < 1e-11 and eig[1] > 0
    vals, V = eig[1:], basis[:, 1:]
    Z = A@V
    gram = Z.T @ Z / np.add.outer(vals, vals)
    G = V @ gram @ V.T
    assert np.max(abs(C@G+G@C-(A.T@A).toarray())) < 1e-11
    top = np.linalg.eigvalsh(gram)[-1]
    p = x@G@x
    return vals[0], sqrt(p * top), np.sqrt(p*np.diag(Y@G@Y.T))


def tv(p, q):
    return .5*np.linalg.norm(p-q, 1)


def example(n, sc):
    rates, d, obs = graph(n, sc)
    H, U, W, h = layers(rates, d)
    C = (U.T@H@U).toarray()
    s = np.sqrt(d)
    direct = laplacian(rates*np.minimum.outer(d,d))/np.outer(s,s)
    assert np.max(abs(C-direct)) < 1e-12
    A = H@U - U@sparse.csr_matrix(C)
    M = d.sum()
    x = np.eye(len(d))[0]/sqrt(n)
    eq = d/M
    c, op, err = gram(C, A, x, obs*s)
    beta = np.linalg.eigvalsh(laplacian(rates))[-1]
    bound = sqrt(M)*op/2
    assert bound <= sqrt(M/n-1)*beta/4 + 1e-10
    B = U.T@W
    K = (B@B.T).toarray()
    eta = 1 - np.linalg.eigvalsh(K)[-2]
    assert eta >= min(d)/max(d)-1e-12 and np.max(abs(K@s-s)) < 1e-11
    print(f"n={n} sc={sc} D=[{min(d)},{max(d)}] M={M} compressed={H.shape[0]}")
    print("beta, h, coarse gap, eta", *(f"{v:.9g}" for v in (beta, h, c, eta)))
    print("large-r prefactors TV, N, Eout", *(f"{v:.9g}" for v in (bound, *err)))
    aligned = s * (U.T@expm_multiply(-T*H, U@x))
    mixed = s * expm_multiply(-T*C, x)
    print("t=31/8 N,Eout aligned and mixed", *(f"{v:.9f}" for v in (*(obs@aligned), *(obs@mixed))))
    print("slow tau, N, Eout, TV from equilibrium")
    Y = np.eye(len(d))-K
    for tau in (0, .1, 1, 5, np.inf):
        p = eq if np.isinf(tau) else s*expm_multiply(-tau*Y, K@x)
        if np.isfinite(tau):
            check = s*(B@expm_multiply(-tau*(sparse.eye(B.shape[1])-B.T@B), B.T@x))
            assert tv(p, check) < 1e-10
        assert min(p) > -1e-12 and abs(p.sum()-1) < 1e-10
        print(tau, *(f"{v:.9f}" for v in (*(obs@p), tv(p,eq))))
    if n == 16:
        Q = sparse.eye(H.shape[0]) - U@U.T
        r = 8.
        exact = s*(U.T@expm_multiply(-T*(H+r*Q), U@x))
        print("r=8, t=31/8 observed TV, bound", tv(exact,mixed), bound/r)
        assert tv(exact,mixed) < bound/r and np.all(abs(obs@(exact-mixed)) < err/r)
        if not sc:
            r = .001
            t = 1/r
            exact = s*(U.T@expm_multiply(-t*(H+r*Q), U@x))
            fast = (sparse.eye(H.shape[0])-W@W.T)@(U@x)
            approx = s*(expm_multiply(-Y, K@x) + U.T@expm_multiply(-t*H,fast))
            b = .75*sqrt(M/n-1)*r/h
            print("r=.001, t=1000 observed TV to composite, bound", tv(exact,approx), b)
            assert tv(exact,approx) < b
    return obs@aligned, obs@mixed, err, (h, eta, bound)


def main():
    for n in (16, 64, 400):
        a, b, e, _ = example(n, 0)
        c, d, f, (h, eta, bound) = example(n, 1)
        assert .00685 < h < .00686 and .784 < eta < .788 and bound < .297
        print("differences N,Eout aligned and mixed", c-a, d-b)
        assert c[1] > a[1] and d[1] < b[1]
        small = (c[1]-a[1])/(40*T)
        large = (f[1]+e[1])/(b[1]-d[1])
        print("Eout sign cutoffs small r, large r", small, large)
        assert small > .000074 and large < 161.


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
