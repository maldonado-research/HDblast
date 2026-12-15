"""Vacuum flavour coherence test, with an analytic lifetime and finite-time propagation."""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

N = 160
BLOCKS = (54, 53, 53)
MU = 0.01
FILE = Path(__file__).with_suffix(".csv")
assert sum(BLOCKS) == N


def coefficient(n, jensen=False):
    """Contribution to the inverse-gap sum for a unit-width interval."""
    return 2 * math.fsum((n-d) * ((n-d if jensen else n-1) / d)**2 for d in range(1, n))


def metric(d, r):
    """Explicit integral of the squared propagator for distinct masses."""
    u = np.sqrt(r)
    inv = d[:, None] - d[None, :]
    np.fill_diagonal(inv, np.inf)
    inv = 1 / inv
    q = -((r[:, None] + r[None, :]) * inv).sum(axis=1) / (2*u)
    ratio = u[:, None] / u[None, :]
    P = (np.outer(q, u) - np.outer(u, q) - 1j*(ratio + ratio.T)) * (inv/2)
    np.fill_diagonal(P, 1/r - (P.real * ratio.T).sum(axis=1))
    assert np.max(abs(P - P.conj().T)) < 1e-10
    Pu = P @ u
    assert np.max(abs(Pu - 1/u - 1j*q)) < 1e-9
    residual = (1j * (d[:, None] - d[None, :]) * P
                - (np.outer(Pu, u) + np.outer(u, Pu.conj())) / 2 + np.eye(len(d)))
    assert np.max(abs(residual)) < 2e-9
    assert math.isclose(P.trace().real, np.sum(1/r + q*q), rel_tol=1e-12)
    return P


def survival_degenerate(t):
    return (N-len(BLOCKS) + math.fsum(math.exp(-n*t) for n in BLOCKS)) / N


class Block:
    """Time is in units of one reference lifetime. Amplitudes evolve by A."""
    def __init__(self, n, gamma, delta, fractional):
        R = delta / gamma
        d = (np.arange(n) / (n-1) - 0.5) * R
        r = 1 + gamma*d if fractional else np.ones(n)
        self.free = np.sum(1/r)
        self.mean = self.free * (1 + (gamma*(n-1)/2)**2 if fractional else 1) + coefficient(n)/R**2
        P = metric(d, r)
        assert math.isclose(P.trace().real, self.mean, rel_tol=2e-12)
        u = np.sqrt(r)
        A = -1j*np.diag(d) - np.outer(u, u)/2
        z, V = np.linalg.eig(A)
        assert np.linalg.cond(V) < 10
        # The imaginary part can be 10^9 times the real part. Evaluate loss
        # using the exact quadratic form on each normalized eigenvector.
        widths = abs(u @ V)**2 / np.sum(abs(V)**2, axis=0)
        assert np.max(abs(-2*z.real - widths)) < 1e-11 + 1e-14*R
        assert abs(widths.sum()-n) < 1e-9
        p_min, p_max = np.linalg.eigvalsh(P)[[0, -1]]
        assert p_min > 0
        assert widths.min() >= (1-1e-8)/p_max and widths.max() <= (1+1e-8)/p_min
        self.low, self.high = widths.min(), widths.max()
        self.error = np.max(abs(np.sort(widths) / np.sort(r) - 1))
        # Trace of K(t)^dagger K(t) with K=V exp(diag(z)t) V^{-1}.
        # Keep overlap terms because the right eigenvectors need not be orthogonal.
        z = -widths/2 + 1j*z.imag
        Vinv = np.linalg.inv(V)
        self.pair = z.conj()[:, None] + z[None, :]
        self.weight = (V.conj().T @ V) * (Vinv @ Vinv.conj().T).T
        assert abs(self.survivors(0)-n) < 1e-9
        assert math.isclose(-np.sum(self.weight/self.pair).real, self.mean, rel_tol=5e-9)
        if R <= 10001:
            for t in [1, 10]:
                direct = np.sum(abs(expm(t*A))**2)
                assert math.isclose(direct, self.survivors(t), rel_tol=1e-8, abs_tol=1e-10)

    def survivors(self, t):
        return np.sum(self.weight * np.exp(self.pair*t)).real


def row(gamma, delta, fractional):
    R = delta/gamma
    data = dict(width_law="fractional" if fractional else "absolute", mu=MU, gamma=gamma,
                spread=delta, span_in_widths=R)
    if not delta:
        for n in set(BLOCKS):
            A = np.full((n, n), -0.5)
            assert math.isclose(np.sum(abs(expm(A))**2), n-1+math.exp(-n), rel_tol=1e-12)
        return dict(data, free_mean=1., mean="inf", min_width=0., max_width=float(max(BLOCKS)),
                    max_sorted_error=float(max(BLOCKS)-1), survival_1=survival_degenerate(1),
                    survival_10=survival_degenerate(10), time_99="inf")
    models = {n: Block(n, gamma, delta, fractional) for n in sorted(set(BLOCKS))}
    blocks = [models[n] for n in BLOCKS]

    def survival(t):
        result = math.fsum(b.survivors(t) for b in blocks)/N
        assert math.exp(-t) - 1e-10 <= result <= 1 + 1e-10
        return result

    mean = math.fsum(b.mean for b in blocks)/N
    # Integral of S equals mean, hence S(t) <= mean/t.
    t99 = brentq(lambda t: survival(t)-0.01, 0, 101*mean)
    assert abs(survival(t99)-0.01) < 1e-10
    return dict(data, free_mean=math.fsum(b.free for b in blocks)/N, mean=mean,
                min_width=min(b.low for b in blocks), max_width=max(b.high for b in blocks),
                max_sorted_error=max(b.error for b in blocks),
                survival_1=survival(1), survival_10=survival(10), time_99=t99)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    print("Equal spacing and spacing-independent lower coefficient",
          *(sum(coefficient(n, j) for n in BLOCKS)/N for j in [False, True]))
    # A nonsymmetric test with unrelated widths checks the general metric as well.
    d = np.array([-2.8, -2.3, 0., 0.01, 1.9])
    metric(d, np.array([1., 1.35, 0.82, 1.02, 0.9]))
    rows = [row(g, spread, fractional) for fractional in [True, False]
            for g in [1e-10, 1e-8, 1e-6, 1e-4] for spread in [0., 1e-4, 1e-2, 1e-1]]
    if args.write:
        with FILE.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for rec in rows:
                writer.writerow({k: v if isinstance(v, str) else format(v, ".14g") for k,v in rec.items()})
    with FILE.open(encoding="utf-8") as f:
        for expected, actual in zip(csv.DictReader(f), rows, strict=True):
            assert list(expected) == list(actual)
            for key, value in actual.items():
                if isinstance(value, str):
                    assert value == expected[key]
                else:
                    atol = 1e-10 if key == "max_sorted_error" else 0.
                    assert math.isclose(float(expected[key]), value, rel_tol=2e-8, abs_tol=atol), (key, expected[key], value)
    print("Verified", len(rows), FILE.name)


if __name__ == "__main__":
    main()
