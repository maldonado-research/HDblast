"""Stationary scattering of two slabs with independent chains."""

import numpy as np
from scipy.special import roots_legendre
from scipy.sparse.linalg import LinearOperator, gmres
from scipy.linalg import eig

from basis import Tail, GAPS, L


def mesh(n, alpha, p=3):
    """The endpoint atom and square roots of complex quadrature weights."""
    x, w = roots_legendre(n)
    t = (x + 1) * 0.5
    y = np.pi * t**p
    k = y - 1j * alpha * np.sin(y)
    a = 65 / 8 - 2 * np.cos(k)
    wt = w * (1 - 1j * alpha * np.cos(y)) * p * t ** (p - 1)
    f = np.sin(k) * np.sqrt(wt / (8 * a))
    return np.r_[0, a], np.r_[np.sqrt(63 / 64), f]


def active(e, v):
    """Active bit and its chain. Rows and columns of each block use the same mesh."""
    d = np.r_[e, e - 1 / 8]
    R = 2 * np.outer(v, v) - np.eye(len(e))
    H = np.diag(d) + np.kron([[0, 1], [1, 0]], R)
    h, P = eig(H)
    return d, h, P, np.linalg.inv(P)


def slab(E, spec):
    """Reflection and transmission matrices, batched over spectator states."""
    d, h, U, W = spec
    k = np.sqrt(20 * (E - d[:, None] - d[None, :]) + 0j)
    q = np.sqrt(20 * (E - d[:, None] - h[None, :]) + 0j)
    t = np.tan(q * (L / 2))

    def S(f):
        D = (U * f[:, None, :]) @ W
        a = np.arange(len(h))
        D[:, a, a] -= 1j * k
        out = np.linalg.inv(D) * (-2j * k[:, None, :])
        out[:, a, a] -= 1
        return out

    plus, minus = S(-q * t), S(q / t)
    return k, (plus + minus) * 0.5, (plus - minus) * 0.5


def multiply(A, x):
    return (A @ x[..., None])[..., 0]


def solve(sl, gap, field, rtol=3e-13):
    """Reflection with exchange reduces the two incident directions to two solves."""
    k, R, T = sl
    n = len(k) // 2
    source = np.zeros_like(k)
    source[0, 0] = 1
    g = multiply(T, source)
    r = multiply(R, source)
    phi = np.exp(1j * k * gap)

    def step(sign):
        def op(x):
            z = x.reshape(k.shape)
            return (z - sign * multiply(R, phi * z.T)).ravel()

        it = []
        M = LinearOperator((k.size, k.size), matvec=op, dtype=complex)
        x, flag = gmres(
            M,
            g.ravel(),
            restart=100,
            maxiter=24,
            rtol=rtol,
            callback=it.append,
            callback_type="pr_norm",
        )
        if flag:
            raise ValueError((gap, len(it), it[-1]))
        y = sign * phi * x.reshape(k.shape).T
        return r + multiply(T, y), len(it), x.reshape(k.shape) + y

    a, na, aa = step(1)
    b, nb, bb = step(-1)

    def flux(x):
        return np.sum(abs(x[::n, ::n]) ** 2 * k[::n, ::n].real) / k[0, 0].real

    r0, t0 = flux((a + b) / 2), flux((a - b) / 2)
    pl = np.stack([source + (a + b) / 2, (a - b) / 2])
    pr = np.stack([(aa + bb) / 2, (aa - bb) / 2])
    return r0, t0, field(pl, pr), max(na, nb)


class Model:
    def __init__(self, n, alpha, p=2.5, order=80, sites=10, gaps=GAPS):
        e, v = mesh(n, alpha, p)
        self.spec = active(e, v)
        self.v = v
        self.tail = tail = Tail(sites, order)
        self.modes = {d: tail.matrix(d, e, v) for d in gaps}

    def set_energy(self, E):
        """Build slab matrices once per energy, then reuse across gaps."""
        self.E = E
        self.sc = slab(E, self.spec)
        d, h, U, W = self.spec
        q = np.sqrt(20 * (E - d[:, None] - h[None, :]) + 0j)
        self.M = (np.sin(self.tail.x[:, None, None] * q * L) / np.sin(q * L)).reshape(
            len(self.tail.x), -1
        )
        self.end = U.reshape(2, len(self.v), len(h)).transpose(0, 2, 1) @ self.v

    def project(self, pl, pr):
        # Boundary fields are already recombined. The right slab uses reflected axes.
        W = self.spec[-1]
        u = pl @ W.T
        v = pr @ W.T
        x = self.M.shape[0]
        y = self.M[:, None, :] * v.reshape(2, -1) + self.M[::-1, None, :] * u.reshape(
            2, -1
        )
        z = y.reshape(x, 2, len(W), len(W)) @ self.end.T
        return z.transpose(1, 0, 2, 3).reshape(2, -1)

    def run(self, d):
        """Free fluxes, twelve projected currents and largest iteration count."""
        r, t, y, it = solve(self.sc, d, field=self.project)
        levels, F = self.modes[d]
        a = self.E - levels + 49 / 8
        rho = np.sqrt(np.maximum(0, 1 - ((a - 65 / 8) / 2) ** 2)) / (8 * np.pi * a)
        partial = abs(y @ F.T) ** 2 * rho * 20 * np.pi / np.sqrt(20 * self.E)
        return r, t, partial, it
