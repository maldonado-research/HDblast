"""Second-moment, polarization and compact-support checks for ensemble.md."""
import itertools
import math

import numpy as np
from scipy.special import spherical_jn


def _orientation():
    # An exact second-moment design on rotations of a unit STF seed.
    # Diagonal differences span two directions, off-diagonals three.
    I = np.eye(3)
    mean = np.zeros((3, 3))
    covariance = np.zeros((3, 3, 3, 3))
    for i, j in itertools.combinations(range(3), 2):
        P = np.outer(I[i], I[i]) - np.outer(I[j], I[j])
        X = np.outer(I[i], I[j]) + np.outer(I[j], I[i])
        for T, weight in [(P, 2/5), (X, 3/5)]:
            for sign in (-1, 1):
                u = sign*T/math.sqrt(2)
                mean += weight*u/6
                covariance += weight*np.einsum('ij,kl->ijkl', u, u)/6
    stf = (np.einsum('ik,jl->ijkl', I, I) + np.einsum('il,jk->ijkl', I, I))/2
    stf -= np.einsum('ij,kl->ijkl', I, I)/3
    assert np.max(abs(mean)) < 1e-15
    assert np.max(abs(covariance - stf/5)) < 1e-15


def _extrema(S, D, rank):
    e, q = np.linalg.eigh(S)
    assert np.count_nonzero(e > 1e-10) == rank and e.min() > -1e-10
    W = q[:, -rank:]/np.sqrt(e[-rank:])
    return np.linalg.eigvalsh(W.T @ D @ W)


def _helicity():
    # Five equal strengths, four identical signs and one mirror.
    U = np.array([[2, 3], [-1, 4], [3, 2]], dtype=np.int64)
    S = 5*U @ U.T
    D = 3*U @ U[:, ::-1].T
    sector = []
    for sigma in (-1, 1):
        response = np.array([sigma*U[:, 0] + sign*U[:, 1] for sign in (1, 1, 1, 1, -1)])
        C = response.T @ response
        assert np.array_equal(C, S + sigma*D)
        sector.append(C)
    def det(X):
        return X[0, 0]*X[1, 1] - X[1, 0]*X[0, 1]
    assert det(S) > 0 and 25*det(D) == -9*det(S)
    assert 25*det(sector[0]) == 25*det(sector[1]) == 16*det(S)
    assert np.max(abs(D @ np.linalg.pinv(S) @ D - (9/25)*S)) < 1e-10
    for L in (np.eye(3), np.eye(3)[:2], np.array([[2, 1, 0], [1, -1, 3]])):
        roots = _extrema(L @ S @ L.T, L @ D @ L.T, 2)
        assert np.max(abs(roots - np.array([-.6, .6]))) < 1e-12
    # Collapse to a single time with B=0. The handed mixture is now invisible.
    L = np.array([[4, -3, 0]])
    assert _extrema(L @ S @ L.T, L @ D @ L.T, 1)[0] == 0
    # Two distinct populations, bound survives but equality need not.
    U2 = np.array([[1, 1], [3, 2], [0, 5]], dtype=np.int64)
    S2 = 5*U2 @ U2.T
    D2 = U2 @ U2[:, ::-1].T
    assert np.max(abs(_extrema(S+S2, D+D2, 3))) <= .6 + 1e-12
    assert np.max(abs(_extrema(2*S, D-D, 2))) == 0


def _finite():
    # Exact integer enumeration of 10^3 draws. Real unit vectors sampled
    # uniformly from the signed coordinate axes have the required moments.
    d = 5
    unit = np.eye(d, dtype=np.int64)
    vectors = np.concatenate((unit, -unit))
    assert np.array_equal(vectors.T @ vectors, 2*unit)
    assert not vectors.sum(axis=0).any()
    indices = np.array(list(itertools.product(range(2*d), repeat=3)))
    count = len(indices)
    a = np.array([[1, 2, 3], [2, -1, 1]], dtype=np.int64)
    Y = a @ vectors[indices]
    C = a @ a.T
    delta = Y @ Y.transpose(0, 2, 1) - C
    assert not delta.sum(axis=0).any()
    witness = np.array([2, -3], dtype=np.int64)
    x = witness @ a
    scalar = witness @ delta @ witness
    assert d*(scalar @ scalar) == 2*count*((x @ x)**2 - sum(x**4))
    adj = np.array([[C[1, 1], -C[0, 1]], [-C[1, 0], C[0, 0]]])
    det = (C @ adj)[0, 0]
    assert det > 0
    # trace(adj(C) delta adj(C) delta) avoids floating-point square roots.
    B = adj @ delta
    squared = np.trace(B @ B, axis1=1, axis2=2)
    leverage = np.diag(a.T @ adj @ a)
    assert d*squared.sum() == count*(6*det**2 - 2*(leverage @ leverage))


def support():
    """Partial covariance sums of a synthetic stress at separation .03."""
    rho, angle = 2/235, .03
    assert angle > 2*rho
    n = np.arange(3, 8193, dtype=float)
    w = spherical_jn(13, n*rho)/(spherical_jn(13, rho)*n**13)
    base = (n**2-4)*(w*n*(n**2-1))**2
    even = base*(1+(n/1000)**2)
    odd = base*(2*n/1000)
    # Sum the two helicity addition kernels using the binomial recurrence.
    z = np.exp(-2j*angle)
    accum = 0j
    kernel = []
    for ell in range(2, 8192):
        accum = math.comb(ell+2, 4) + z*accum
        kernel.append(accum/math.comb(ell+3, 5))
    K = np.array(kernel)*np.exp(1j*(n-1)*angle)
    assert np.max(abs(K)) < 1+1e-12
    assert abs(K[0] - np.exp(2j*angle)) < 1e-14
    assert abs(even @ K.real) < 1e-12*even.sum()
    assert abs(odd @ K.imag) < 1e-12*even.sum()
    rows = []
    for cutoff in (128, 256, 1024, 1807):
        t = cutoff - 2
        norm = even[:t].sum()
        pp = (even[:t] @ K.real[:t])/norm
        xp = -(odd[:t] @ K.imag[:t])/norm
        rows.append(dict(cutoff=cutoff, PP=float(pp), XP=float(xp)))
    assert -.012851 < rows[2]['PP'] < -.012849
    assert -.007732 < rows[2]['XP'] < -.007730
    return rows


def run():
    """Illustrative pointwise probability bounds for a two-clock experiment."""
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    _orientation()
    _helicity()
    _finite()
    support()
    rows = []
    xi = .6
    for n in (32, 128, 500, 1024, 1807):
        d = n*n - 4
        eps = math.sqrt(240/d)
        lo = (xi-eps)/(1-xi*eps)
        hi = (xi+eps)/(1+xi*eps)
        assert 0 < eps < 1 and 0 < lo < xi < hi < 1
        rows.append(dict(n=n, d=d, xi=xi, epsilon95=eps, lower95=lo,
                         upper95=hi, rms_limit=math.sqrt(2/d)))
    return rows


if __name__ == '__main__':
    for row in run() + support():
        print(row)
