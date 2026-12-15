"""Pulse-area checks for a flat A contact and one shared B excitation.

Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B area.py.
The 18-state check reuses the physical boson and fermion operators of
overlap.py. Larger examples work directly in the fermion representation.
"""
from math import pi, sqrt
from pathlib import Path
import runpy

import numpy as np


DELTA = sqrt(2) - 1
TOL = 2e-12


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOL, rtol=0)


def bounds(k):
    """Current cap and plain and parity lower bounds for deterministic filling."""
    assert k >= 2
    cap = DELTA * sqrt(k-1) / k
    return cap, (k-1) / cap, (k-2 + pi/2) / cap


def current(h, dark, parity):
    """Check Hermiticity and that only adjacent dark numbers communicate."""
    j = 1j * (h @ dark - dark @ h)
    check(j, j.conj().T)
    check(parity @ j + j @ parity, 0.)
    dj = dark @ j - j @ dark
    check(dark @ dj - dj @ dark, j)
    return j


def norm_hermitian(matrix):
    return float(np.max(np.abs(np.linalg.eigvalsh(matrix))))


def physical_check():
    model = runpy.run_path(str(Path(__file__).with_name("overlap.py")))
    terms = model["build"]()
    occupied = model["OCC"][model["ACTIVE"], :model["NF"]]
    # On this invariant sector each fermion string fixes both boson numbers.
    idx = np.ravel_multi_index(occupied.T, (2,)*model["NF"])
    assert len(np.unique(idx)) == len(idx) == 18
    lower = model["lower"]
    minus = (lower(3) - lower(4)) / sqrt(2)
    dark = (minus.T @ minus)[np.ix_(idx, idx)]
    check(dark @ dark, dark)
    parity = np.eye(18) - 2*dark
    h1, h2, hd = [model["hamiltonian"](term, w)
                  for term, w in zip(terms, [.5, .5, 23/25])]
    cap, plain, improved = bounds(2)
    norms = [norm_hermitian(current(h, dark, parity)) for h in (h1, h2, hd)]
    check(norms, cap)

    psi = model["ket"](1, 1, 1, 0, 0, 0, 0, 0, 0)
    angles = [pi/2, 5*pi/sqrt(3), pi/2, pi/(2*sqrt(2))]
    trajectory = [np.vdot(psi, dark @ psi)]
    for h, angle in zip([h1, hd, h2, hd], angles):
        psi = model["evolve"](h, angle, psi)
        trajectory.append(np.vdot(psi, dark @ psi))
    check(trajectory, [0., 0., 1., 1., 1.])
    check(model["measure"](psi, model["bp"] + model["bm"]), 3.)
    assert plain < improved < sum(angles)
    print("Physical current norms", *(f"{y:.12f}" for y in norms))
    print("Initial and post-pulse dark means", *(f"{y.real:.9f}" for y in trajectory))
    print("Plain lower, parity lower, actual area", plain, improved, sum(angles))


def annihilator(n, j):
    """Fock basis with mode zero at the least significant bit."""
    states = np.arange(2**n)
    cols = states[(states & (1 << j)) != 0]
    rows = cols - (1 << j)
    matrix = np.zeros((2**n, 2**n))
    mask = (1 << j) - 1
    matrix[rows, cols] = [(-1)**(int(i) & mask).bit_count() for i in cols]
    return matrix


def encoded_check(k):
    # All A occupations and one active A donor, ordered before the B sector.
    # The B sector has basis d occupied or B_i occupied, one excitation total.
    modes = [annihilator(k+1, i) for i in range(k)]
    donor = annihilator(k+1, k)
    nums = [c.T @ c for c in modes]
    labels = np.arange(1, k+1)
    u = np.exp(0.2j * labels**2) / sqrt(k)
    g = labels * np.exp(-0.3j * labels) / np.linalg.norm(labels)
    bright = sum(w.conjugate() * c for w, c in zip(u, modes))
    nb = bright.conj().T @ bright
    total = sum(nums)
    dark = total - nb
    ident = np.eye(len(dark))
    # (-1)^D = (-1)^N_A (1 - 2 n_bright).
    parity = np.diag((-1.)**np.diag(total)) @ (ident - 2*nb)
    check(parity @ parity, ident)
    cap, plain, improved = bounds(k)
    base = bright.conj().T @ donor
    check(current(base + base.conj().T, dark, parity), 0.)
    gram = np.zeros_like(dark)
    for i in range(k):
        # A drive, conditioned on B_i being occupied.
        up = base + DELTA * u[i] * (modes[i].T @ donor)
        j = current(up + up.conj().T, dark, parity)
        check(norm_hermitian(j), cap)
        # B drive from d to B_i. Orthogonal output sectors add in J^*J.
        block = g[i] * current(ident + DELTA * nums[i], dark, parity)
        gram += block.conj().T @ block
    b_norm = sqrt(norm_hermitian(gram))
    check(b_norm, cap)
    assert improved > plain
    print(k, f"{cap:.12f}", f"{b_norm:.12f}", f"{plain:.9f}", f"{improved:.9f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    physical_check()
    print("K, current cap, B current norm, plain lower, parity lower")
    for size in range(2, 7):
        encoded_check(size)
