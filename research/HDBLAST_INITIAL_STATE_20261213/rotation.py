"""Exact rotating Clifford field at a single momentum direction."""

import numpy as np
from scipy.linalg import expm

I = np.eye(4, dtype=complex)
sx = np.array([[0, 1], [1, 0]])
sy = np.array([[0, -1j], [1j, 0]])
sz = np.diag([1, -1])
G = np.array([np.kron(sx, s) for s in (sx, sy, sz)] + [np.kron(sz, np.eye(2))])
A, OMEGA, THETA = .7, 1.3, .47
U = np.array([0., 1., 0., 0.])
V = np.array([.8, 0., 0., .6])


def gamma(v):
    return np.einsum("i,ijk->jk", v, G)


def need(ok, what):
    if not ok:
        raise ArithmeticError(what)


def data(r, t):
    theta = THETA + OMEGA * t
    h = A * (U * np.cos(theta) + V * np.sin(theta))
    v = A * OMEGA * (-U * np.sin(theta) + V * np.cos(theta))
    d = -OMEGA**2 * h
    h[2] += r
    return gamma(h), v, d


def trial(r, t):
    H, v0, d0 = data(r, 0)
    HT, vt, dt = data(r, t)
    w = np.hypot(r, A)
    P, N = (I + H / w) / 2, (I - H / w) / 2
    PT, NT = (I + HT / w) / 2, (I - HT / w) / 2
    gen = gamma(V) @ gamma(U)
    R = np.cos(.5 * OMEGA * t) * I + np.sin(.5 * OMEGA * t) * gen
    Heff = H - .5j * OMEGA * gen
    L = -1j * G[2] @ gen
    motion = np.zeros_like(I)
    for s in (-1, 1):
        freq = np.hypot(r + s * OMEGA / 2, A)
        motion += (.5 * (I + s * L)) @ (
            np.cos(freq * t) * I - 1j * np.sin(freq * t) / freq * Heff
        )
    need(np.linalg.norm(R @ H @ R.conj().T - HT) < 1e-11, "rotation")
    need(np.linalg.norm(motion - expm(-1j * t * Heff)) < 2e-11, "exponential")
    propagator = R @ motion
    need(np.linalg.norm(propagator.conj().T @ propagator - I) < 1e-12, "unitarity")

    J1 = P @ gamma(v0) @ N / (4j * w**2)
    J2 = P @ gamma(d0) @ N / (8 * w**3)
    sine, cosine = np.sin(2 * w * t), np.cos(2 * w * t)
    K = .5 * OMEGA * gen
    W = R @ expm(-t * (P @ K @ P + N @ K @ N))
    need(np.linalg.norm(W @ P @ W.conj().T - PT) < 1e-11, "transport")
    Jt = PT @ (gamma(vt) / (4j * w**2) + gamma(dt) / (8 * w**3)) @ NT
    out = []
    for j, graph in enumerate((0 * I, J1, J1 + J2)):
        Y = propagator @ (N + graph)
        inv = np.linalg.inv(I + graph.conj().T @ graph)
        C = Y @ inv @ Y.conj().T
        need(np.linalg.norm(C @ C - C) < 1e-12, "projector")
        cur = np.einsum("ijk,kj->i", G, C - NT).real
        Z = PT @ Y
        energy = 2 * w * np.trace(Z @ inv @ Z.conj().T).real
        if j == 0:
            leading = v0 * sine / r**2
            power = 3
        else:
            leading = (dt - (j == 1) * d0 * cosine) / (2 * r**3)
            power = 4
        ref = (vt @ vt + (j == 0) * (v0 @ v0 - 2 * (vt @ v0) * cosine)) / (4 * r**3)
        off = Jt + (cosine - 1j * sine) * W @ (graph - J1 - J2) @ W.conj().T
        current2 = 2 * np.einsum("ijk,kj->i", G, off).real
        energy2 = 2 * w * np.linalg.norm(off)**2
        out.append([r**power * np.linalg.norm(cur - leading), r**4 * abs(energy - ref),
                    r**4 * np.linalg.norm(cur - current2), r**5 * abs(energy - energy2)])
    return np.array(out)


def check():
    print("Rows give leading current, leading energy, refined current, refined energy.")
    print("Columns give the three initial states in order of preparation.")
    for start in (16, 32, 64, 128, 256):
        values = np.array([trial(r, t) for r in start * np.array([1, 1.25, 1.5, 1.75])
                           for t in (0, .37 / r, .21, .6, .9)])
        worst = values.max(axis=0).T
        # Fixed regression thresholds on this sample, after scaling by powers of r.
        need(np.all(worst[0] < 1.3) and np.all(worst[1:] < .9), (start, worst))
        print(f"r = {start:d} to {start*7//4:d}")
        for row in worst:
            print(*(f"{x:10.6f}" for x in row))


if __name__ == "__main__":
    check()
