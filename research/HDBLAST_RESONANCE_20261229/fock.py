"""Three-level check with Cartesian harmonics and one-mode Fock vectors."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import prod, sqrt
from pathlib import Path
import sys

import numpy as np

LEVEL = np.repeat([1, 2, 3], [1, 4, 9])
LABELS = ("mean", "var", "cov_C", "cov_E", "odd", "reduced", "four")


def harmonics():
    """Return sqrt(volume) times each harmonic as scale and monomials."""
    yield 1., {(): 1}
    for a in range(4):
        yield 2., {(a,): 1}
    for a, b in combinations(range(4), 2):
        yield sqrt(24), {(a, b): 1}
    for b in range(1, 4):
        yield sqrt(3), {(a, a): 1 if a in (0, b) else -1 for a in range(4)}


@lru_cache(None)
def monomial(indices):
    """Average on the unit sphere in four Euclidean dimensions."""
    counts = Counter(indices).values()
    if any(k % 2 for k in counts):
        return 0.
    return prod(prod(range(1, k, 2)) for k in counts) / prod(range(4, 4 + len(indices), 2))


def integral(*polys):
    terms = product(*(p.items() for _, p in polys))
    avg = sum(prod(coeff) * monomial(tuple(sorted(sum(indices, ()))))
              for indices, coeff in (zip(*t) for t in terms))
    return prod(scale for scale, _ in polys) * avg


def vertices(verbose=False):
    """Build the operator in a† a† a a order and its two-particle blocks."""
    basis = list(harmonics())
    gram = np.array([[integral(p, q) for q in basis] for p in basis])
    np.testing.assert_allclose(gram, np.eye(len(basis)), atol=1e-14)
    pairs = list(combinations_with_replacement(range(len(basis)), 2))
    terms = []
    for energy in range(2, 7):
        sector = [(i, j) for i, j in pairs if LEVEL[i] + LEVEL[j] == energy]
        block = np.zeros((len(sector), len(sector)))
        for a, (i, j) in enumerate(sector):
            for b, (k, l) in enumerate(sector):
                idx = [i, j, k, l]
                t = integral(*(basis[r] for r in idx)) / sqrt(prod(LEVEL[idx]))
                if abs(t) < 1e-14:
                    continue
                multiplicity = (1 + int(i == j)) * (1 + int(k == l))
                block[a, b] = 2 * t / sqrt(multiplicity)
                terms.append((i, j, k, l, 2 * t / multiplicity))
        np.testing.assert_allclose(block, block.T, atol=2e-14)
        eigen = np.linalg.eigvalsh(block)
        assert eigen[0] > -2e-14 and eigen[-1] < 1 + 2e-14
        if energy <= 4:
            np.testing.assert_allclose(block @ block, block, atol=2e-14)
            assert np.count_nonzero(eigen > .5) == {2: 1, 3: 4, 4: 10}[energy]
        else:
            spectrum = (np.repeat([0., .5, 1.], [16, 16, 4]) if energy == 5
                        else np.repeat([0., .2, 1/3, 1.], [10, 25, 9, 1]))
            np.testing.assert_allclose(eigen, spectrum, atol=2e-14, rtol=0.)
        if verbose:
            print("pair energy", energy, "eigenvalues and multiplicities",
                  np.unique(np.round(eigen, 12) + 0., return_counts=True))
    return terms


def local_gram(z, cutoff):
    """Columns carry (a†)^p a^q |z> for 0 <= p,q <= 2, index 3p+q."""
    psi = np.zeros(cutoff + 3, complex)
    psi[0] = 1.
    for k in range(2, cutoff + 1, 2):
        psi[k] = z.conjugate() * sqrt((k - 1) / k) * psi[k - 2]
    psi /= np.linalg.norm(psi)
    step = np.sqrt(np.arange(1, len(psi)))
    vec = np.empty((len(psi), 9), complex)
    for q in range(3):
        col = psi
        for p in range(3):
            vec[:, 3 * p + q] = col
            col = np.r_[0., step * col[:-1]]
        psi = np.r_[step * psi[1:], 0.]
    return vec.conj().T @ vec


def direct(z, terms, cutoff=128):
    """Contract Fock amplitudes, preserving each oscillator and its parity."""
    d = len(LEVEL)
    # Apply the identity, h, C, E, N1, N2 and N3 to |psi>.
    A = np.zeros((1 + d + len(terms), 7))
    A[0, 0] = 1.
    A[1:d + 1, 2] = 1.
    A[1:d + 1, 3] = LEVEL
    A[1:d + 1, 4:] = np.eye(3)[LEVEL - 1]
    ops = np.zeros((len(A), d), dtype=int)
    ops[1:d + 1] = 4 * np.eye(d, dtype=int)
    for r, (i, j, k, l, w) in enumerate(terms, 1 + d):
        ops[r, i] += 3
        ops[r, j] += 3
        ops[r, k] += 1
        ops[r, l] += 1
        A[r, 1] = w
    g = [local_gram(x, cutoff) for x in z]
    parity = (ops % 2) @ (1 << np.arange(d))
    gram = np.zeros((7, 7), complex)
    odd = 0.
    for tag in np.unique(parity):
        use = parity == tag
        local = ops[use].T
        block = np.ones((local.shape[1], local.shape[1]), complex)
        for codes, n in zip(local, LEVEL):
            block *= g[n - 1][np.ix_(codes, codes)]
        contribution = A[use].T @ block @ A[use]
        gram += contribution
        if tag & 1:
            odd += contribution[1, 1].real
    np.testing.assert_allclose(gram.imag, 0., atol=3e-14 * max(1., gram[1, 1].real))
    np.testing.assert_allclose(gram[0, 0], 1., atol=3e-14, rtol=0.)
    mean = gram[0, 1].real
    cov = (gram - np.outer(gram[:, 0], gram[0, :])).real
    var, cov_C, cov_E = cov[1, 1:4]

    def residual(span):
        v = cov[span, 1]
        return var - v @ np.linalg.lstsq(cov[span, span], v, rcond=None)[0]

    return np.array([mean, var, cov_C, cov_E, odd,
                     residual(slice(2, 4)), residual(slice(4, 7))])


def odd_three(z):
    a, b, c = z
    return 2 * abs(b*b + a*c)**2 / ((1 - abs(a)**2) * (1 - abs(b)**2)**2 * (1 - abs(c)**2))


def finite_time(terms):
    """Assemble the full C=4, E=8 matrix at M=3 before using symmetry."""
    d = len(LEVEL)
    states = [tuple(np.bincount(m, minlength=d))
              for m in combinations_with_replacement(range(d), 4)
              if sum(LEVEL[list(m)]) == 8]
    index = {state: b for b, state in enumerate(states)}
    assert len(index) == 170
    h = np.zeros((170, 170))
    for b, state in enumerate(states):
        for i, j, k, l, w in terms:
            m = list(state)
            if m[l] == 0:
                continue
            w *= sqrt(m[l])
            m[l] -= 1
            if m[k] == 0:
                continue
            w *= sqrt(m[k])
            m[k] -= 1
            m[j] += 1
            m[i] += 1
            h[index[tuple(m)], b] += w * sqrt(m[i] * (m[j] - int(i == j)))
    np.testing.assert_allclose(h, h.T, atol=2e-14)
    n = np.array([m[0] for m in states])
    odd = n == 1
    def coefficients(z):
        return np.array([prod(sqrt((r - 1) / r) * z[level-1].conjugate()
                              for p, level in zip(m, LEVEL) for r in range(2, p+1, 2))
                         if all(p % 2 == 0 for p in m) else 0. for m in states])

    # Squeezed coefficients with z powers and vacuum amplitude stripped.
    v = coefficients(np.ones(3))
    a, b = v * (n == 2), v * (n == 0)
    X = np.column_stack((a / 1.5, odd * (h @ a) / sqrt(2), b / sqrt(3)))
    small = np.array([[14/3, sqrt(8)/3, 0.], [sqrt(8)/3, 5., sqrt(2/3)],
                      [0., sqrt(2/3), 4.]])
    np.testing.assert_allclose(X.T @ X, np.eye(3), atol=2e-14, rtol=0.)
    np.testing.assert_allclose(h @ X, X @ small, atol=2e-14, rtol=0.)
    energy, U = np.linalg.eigh(h)
    for last in (.16, -.16, .16j):
        z = np.array([.25, .2, last], complex)
        x, y = z[0]*z[2], z[1]**2
        p0 = prod((1 - abs(z)**2)**(.5 * np.arange(1, 4)**2))
        initial = sqrt(p0) * coefficients(z)
        first = h @ initial
        second = h @ first
        cubic = np.vdot(first[odd], second[odd]).imag
        np.testing.assert_allclose(cubic, -(4/3)*p0*(x*y.conjugate()).imag, atol=1e-16)
        if last == -.16:
            np.testing.assert_allclose(first[odd], 0., atol=1e-15)
            q4 = np.linalg.norm(second[odd])**2 / 4
            np.testing.assert_allclose(q4, (2/9)*p0*z[1]**4, rtol=2e-14)
        evolved = U @ (np.exp(-3j*np.pi*energy) * (U.T @ initial))
        prob = np.linalg.norm(evolved[odd])**2
        expected = (8/25)*p0*abs(x - y)**2
        np.testing.assert_allclose(prob, expected, atol=1e-26, rtol=2e-13)
        print("C=4 E=8, z3 =", last, "odd joint probability at 3pi", prob)


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from rates import moments

    terms = vertices(verbose=True)
    finite_time(terms)
    print(len(terms), "terms with unordered creation and annihilation pairs")
    tests = {
        "vacuum": [0., 0., 0.],
        "one": [.25, 0., 0.],
        "middle": [0., .2, 0.],
        "aligned": [.25, .2, .16],
        "cancel": [.25, .2, -.16],
        "detuned": [.25, .21, -.17],
        "complex": [.21 + .07j, -.12 + .14j, .03 - .2j],
        "large": [.95, .25 + .10j, .13 - .07j],
    }
    tests["rotated"] = np.array(tests["complex"]) * np.exp(1j * (.7 - .4 * np.arange(1, 4)))
    results = {}
    print("case", *LABELS, "max_abs_error")
    for case, data in tests.items():
        z = np.asarray(data, complex)
        actual = direct(z, terms, cutoff=4096 if case == "large" else 128)
        results[case] = actual
        check = moments(z)
        expected = np.array([check[key] for key in LABELS])
        np.testing.assert_allclose(actual, expected, atol=5e-13, rtol=1e-12)
        np.testing.assert_allclose(actual[4], odd_three(z), atol=1e-14, rtol=1e-12)
        print(case, *(f"{v:.13g}" for v in actual), f"{np.max(abs(actual - expected)):.2g}")
    np.testing.assert_allclose(results["rotated"], results["complex"], atol=2e-14, rtol=0.)
    delta = results["aligned"] - results["cancel"]
    np.testing.assert_allclose(delta, delta[4]*np.array([0, 1, 0, 0, 1, 1, 1]),
                               atol=2e-14, rtol=0.)


if __name__ == "__main__":
    main()
