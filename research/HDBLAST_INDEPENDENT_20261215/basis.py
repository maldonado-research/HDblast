"""Tail eigenfunctions on a finite section, matched in continuous space."""

from pathlib import Path
import numpy as np
from scipy.special import roots_legendre

L = 9.7
LEVELS = np.loadtxt(Path(__file__).with_name("levels.csv"), delimiter=",", skiprows=1)
GAPS = LEVELS[:, 0]
FLIP = np.array([[0.0, 1.0], [1.0, 0.0]])
NUM = np.diag([0.0, 1 / 8])


class Tail:
    def __init__(self, n, order):
        x, w = roots_legendre(order)
        self.x = (1 + x) / 2
        self.w = w / 2
        self.n = n
        h = np.diag([1 / 8] + [65 / 8] * (n - 1)) + np.eye(n, k=-1) + np.eye(n, k=1)
        F = np.kron(h, np.eye(4)) - np.kron(
            np.eye(n), np.kron(NUM, np.eye(2)) + np.kron(np.eye(2), NUM)
        )
        A = F - np.kron(np.eye(n), np.kron(FLIP, np.eye(2)))
        B = F + np.kron(np.diag([1] + [-1] * (n - 1)), np.kron(np.eye(2), FLIP))
        self.eigs = [np.linalg.eigh(x) for x in [F, A, B]]

    def mode(self, gap, edge):
        beta = edge - 49 / 8
        free, first, last = [(np.sqrt(20 * (h - beta) + 0j), u) for h, u in self.eigs]
        f, V = free
        k = (V * f.real) @ V.T
        slabs = [(first, L), (last, L)]
        if gap:
            slabs.insert(1, (free, gap))
        m = len(k)
        D = np.zeros((m * (len(slabs) + 1),) * 2)
        D[:m, :m] = k
        D[-m:, -m:] = k
        for i, ((p, u), ell) in enumerate(slabs):
            a = (u * (p / np.tanh(p * ell)).real) @ u.T
            b = (u * (-p / np.sinh(p * ell)).real) @ u.T
            t = slice(i * m, (i + 2) * m)
            D[t, t] += np.block([[a, b], [b, a]])
        values, U = np.linalg.eigh(D)
        j = np.argmin(abs(values))
        if abs(values[j]) > 3e-8:
            raise ValueError((gap, edge, values[j]))
        vec = U[:, j].reshape(-1, m)
        norm = np.sum((vec[[0, -1]] @ V) ** 2 / (2 * f.real))
        for i, ((p, u), ell) in enumerate(slabs):
            M = np.sinh(self.x[:, None] * (p * ell)) / np.sinh(p * ell)
            interior = M[::-1].real * (vec[i] @ u) + M.real * (vec[i + 1] @ u)
            norm += ell * self.w @ (interior**2).sum(axis=1)
            if i == 0:
                field = interior @ u.T
        return field.reshape(len(self.x), self.n, 2, 2) / np.sqrt(norm)

    def matrix(self, gap, e, v):
        levels = LEVELS[LEVELS[:, 0] == gap][0, 1:]
        waves = np.array([self.mode(gap, edge) for edge in levels])
        # Endpoint-normalized eigenpolynomials of the passive chain
        poly = np.empty((self.n, len(e)), complex)
        poly[0] = 1
        poly[1] = e - 1 / 8
        for j in range(2, self.n):
            poly[j] = (e - 65 / 8) * poly[j - 1] - poly[j - 2]
        poly[:, 0] = (-1 / 8.0) ** np.arange(self.n)
        # axes are level, spatial quadrature, spectator bit, spectral node, active bit
        V = np.einsum(
            "lxnab,nj->lxbja", waves[:, :, :, ::-1, :], poly * v, optimize=True
        )
        return levels, (V * (2 * L * self.w[None, :, None, None, None])).reshape(
            len(levels), -1
        )
