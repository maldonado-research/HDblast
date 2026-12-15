"""Floating checks of the multi-contact band bound in multi.md. NumPy only."""
from math import ceil, pi, sqrt

import numpy as np


def parameters(x, m, groups):
    n = ceil(x / 2)
    eps = sqrt(3.0**(-2*m) + 4 / (pi*pi * 2**groups))
    return n, 2*n + 1 + 2*m*groups, eps


def check_series():
    """Compare the dyadic expansion to directly integrated Fourier coefficients."""
    for x in [1., 9.5, 32., 64.25]:
        b = np.linspace(-x/2, x/2, 251)
        c = -np.expm1(2j*pi*b) / (2j*pi)
        for m, groups in [(1, 3), (2, 5), (4, 8)]:
            n, _, eps = parameters(x, m, groups)
            error = np.zeros_like(b)
            for sign in [-1, 1]:
                for j in range(groups):
                    h = sign * (n + 1.5 * 2**j)
                    k = sign * (n + np.arange(2**j, 2**(j+1)))[:, None]
                    exact = np.sinc(b-k) * np.exp(1j*pi*(b-k))
                    approx = sum(c * (h-k)**l / (h-b)**(l+1) for l in range(m))
                    assert np.all(np.abs(exact - approx) <= 3.0**(-m)*abs(exact) + 1e-13)
                    error += np.sum(abs(exact - approx)**2, axis=0)
            assert np.max(error) + 4/(pi*pi*2**groups) <= eps**2 + 1e-13


def basis(b, contacts, n, m, groups):
    """Build a numerical basis, rescaling tail columns without changing their span."""
    c = -np.expm1(2j*pi*b) / (2j*pi)
    cols = []
    for k in range(-n, n+1):
        cols.append(np.sinc(b-k) * np.exp(1j*pi*(b-k)))
    for sign in [-1, 1]:
        for j in range(groups):
            h = sign * (n + 1.5 * 2**j)
            for l in range(1, m+1):
                cols.append(c * (1.5 * 2**j / (h-b))**l)
    matrix = np.hstack([v[:, None] * contacts for v in cols])
    u, singular, _ = np.linalg.svd(matrix, full_matrices=False)
    return u[:, singular > 1e-12 * singular[0]]


def check_band():
    # Dimensionless time runs from zero to one. b=-Omega/(2*pi).
    size, r = 401, 2
    x, m, groups = 64.25, 3, 8
    b = np.linspace(-x/2, x/2, size)
    rng = np.random.default_rng(814)
    contacts, _ = np.linalg.qr(rng.normal(size=(size, r)) +
                               1j*rng.normal(size=(size, r)))
    # The two compressed spectral moments do not admit a common eigenbasis.
    first = contacts.conj().T @ ((b/x)[:, None] * contacts)
    second = contacts.conj().T @ ((b/x)[:, None]**2 * contacts)
    assert np.linalg.norm(first @ second - second @ first) > 1e-8
    n, count, eps = parameters(x, m, groups)
    dark = np.linalg.qr(contacts, mode="complete")[0][:, r:]
    eig, vectors = np.linalg.eigh(dark.conj().T @ (b[:, None] * dark))
    dark = dark @ vectors
    coupling = dark.conj().T @ ((-2*pi*b)[:, None] * contacts)
    rho = np.linalg.matrix_rank(coupling)
    frame = basis(eig, coupling, n, m, groups)
    assert frame.shape[1] <= rho*count
    times, weights = np.polynomial.legendre.leggauss(300)
    waves = np.exp(1j*pi*eig[:, None]*(times+1)) * np.sqrt(weights/2)
    targets = np.hstack([waves * col[:, None] for col in coupling.T])
    error = targets - frame @ (frame.conj().T @ targets)
    residual = np.linalg.norm(error) / np.linalg.norm(coupling)
    assert residual <= eps

    # Perfect simultaneous swaps with two new donors at each encounter.
    # Track propagation of the initial holes from an empty band.
    holes = np.eye(size, dtype=complex)
    encounters = np.linspace(0, 1, 180)**1.2
    previous = 0.
    for now in encounters:
        holes *= np.exp(2j*pi*b*(now-previous))[:, None]
        holes -= contacts @ (contacts.conj().T @ holes)
        previous = now
    mean = size - np.linalg.norm(holes)**2
    kept = np.column_stack((contacts, dark @ frame))
    omitted = mean - kept.shape[1] + np.linalg.norm(holes.conj().T @ kept)**2
    bound = r + rho * (count + pi*x*eps)
    assert 0 < mean <= bound < min(size, r*len(encounters))
    assert -1e-9 <= omitted <= rho*pi*x*residual + 1e-9
    print("Contact rank, band dimension, mean, bound", r, size, mean, bound)
    print("Normalized residual, theoretical limit", residual, eps)
    print("Omitted mean", omitted)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_series()
    check_band()
