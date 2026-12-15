"""Finite checks for the equal-energy construction in capacity.md."""
from fractions import Fraction as F
from itertools import combinations

import numpy as np


def geometry(k):
    # Rational coordinates, distinct subset slopes and momentum balance.
    xs = []
    for j in range(1, k+1):
        t = F(1, 4**j)
        x, y = 2*t/(1+t*t), (1-t*t)/(1+t*t)
        assert x*x+y*y == 1
        assert (24*x)**2+(24*y)**2+7**2 == 25**2
        if xs:
            assert 64*x <= 17*xs[-1]
        xs.append(x)
    assert all(x > sum(xs[i+1:]) for i, x in enumerate(xs))
    if k <= 8:
        sums = {sum(sub) for n in range(k+1) for sub in combinations(xs, n)}
        assert len(sums) == 2**k
    assert 28**2*3+7**2 == 49**2 and 25+24 == 49


def translate(k):
    # Verify the sign rule on Slater amplitudes, including fermion signs.
    signs = np.array([[(-1)**((i & a).bit_count()) for a in range(k)]
                      for i in range(k)])
    assert np.array_equal(signs.T @ signs, k*np.eye(k, dtype=int))
    orbitals = [0]
    for n in range(1, k):
        a = min(set(range(k))-set(orbitals))
        after = [a ^ label for label in orbitals]
        assert 0 not in after and len(set(after)) == n
        assert np.array_equal(signs[:, a, None]*signs[:, orbitals], signs[:, after])
        if k <= 8:
            for subset in combinations(range(k), n):
                before = signs[np.ix_(subset, orbitals)]
                shifted = signs[np.ix_(subset, after)]
                factor = np.prod(signs[list(subset), a])
                np.testing.assert_allclose(np.linalg.det(before)*factor, np.linalg.det(shifted),
                                           atol=1e-10, rtol=1e-12)
        orbitals = [0] + after
    assert set(orbitals) == set(range(k))


def two_labels():
    # The K=2 geometry in overlap.md differs from the larger lattice examples.
    assert F(7, 8)**2 + F(15, 64) == 1
    weights = [(1+side*F(7, 8)*F(24, 25))/2 for side in (1, -1)]
    assert weights == [F(23, 25), F(2, 25)]
    assert [(1+w)*F(25, 3) for w in weights] == [16, 9]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    two_labels()
    for size in (2, 4, 8, 16, 32, 64):
        geometry(size)
        translate(size)
        print('Checked lattice and Walsh signs for', size, 'labels')
