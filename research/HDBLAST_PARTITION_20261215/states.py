"""Bound modes of D_x by constant-coefficient matching on half the slab."""
from fractions import Fraction as F
from math import isqrt

import numpy as np
from scipy.optimize import brentq

M = 4 * 5.0
A = 9.7 / 2
DELTA = 1 / 8
N = np.array([0., 2., 1., 1., 2.])
LOW, HIGH = -5.15, -1.10


def _brackets(levels, parity):
    """Compare to scalar square wells with exterior potentials -1/4 and 0."""
    assert levels[0] > LOW
    intervals = []
    for level in levels[levels < HIGH]:
        def phase(beta, outside):
            q = np.sqrt(M * (beta - level))
            decay = np.sqrt(M * (outside - beta))
            return (2 * A * q + 2 * np.arctan(q / decay)) / np.pi

        count = int(phase(HIGH, -2 * DELTA))
        assert count == int(phase(HIGH, 0.))
        for j in range(1 + parity, count + 1, 2):
            def residual(beta, outside):
                return phase(beta, outside) - j

            intervals.append(tuple(brentq(residual, level, HIGH, args=(v,), xtol=1e-14)
                                   for v in (-2 * DELTA, 0.)))
    intervals.sort()
    assert all(right < left for (_, right), (left, _) in zip(intervals, intervals[1:]))
    return intervals


def _slab(s, ell):
    coupling = np.zeros((5, 5))
    coupling[2, :2] = -np.sqrt(2) * np.array([1, s])
    coupling[3, 1] = -np.sqrt(2 * (1 - s*s))
    coupling[1, 4] = ell
    potential = coupling + coupling.T
    levels, basis = np.linalg.eigh(potential - DELTA * np.diag(N))
    return levels, basis, potential


def states(s, ell):
    """Return sorted (beta, parity, kinetic, N, V) for the window [LOW, HIGH].

    Parity 0 is even. V is the expectation of chi times (-C + ell S).
    All three expectations include full-line normalization.
    """
    levels, basis, potential = _slab(s, ell)
    modes = []

    for parity in (0, 1):
        def match(beta):
            q = np.sqrt(M * (beta - levels) + 0j)
            decay = np.sqrt(M * (-DELTA * N - beta))
            # Scaling keeps evanescent columns comparable to the oscillating ones.
            scale = np.exp(-A * q.imag)
            cosine = np.cos(A * q).real
            sine = A * np.sinc(A * q / np.pi).real
            value, deriv = (sine, cosine) if parity else (cosine, -M * (beta - levels) * sine)
            value = value * scale
            deriv = deriv * scale
            matrix = basis * deriv + decay[:, None] * basis * value
            return matrix, q, value, deriv, scale, decay

        for low, high in _brackets(levels, parity):
            beta = brentq(lambda b: np.linalg.det(match(b)[0]), low, high, xtol=1e-14)
            matrix, q, value, deriv, scale, decay = match(beta)
            _, singular, vh = np.linalg.svd(matrix)
            assert singular[-1] < 1e-10 and singular[-2] > 1e-6
            coeff = vh[-1]
            face = basis @ (value * coeff)
            tail = face**2 / (2 * decay)

            # Half-slab overlaps from the endpoint Wronskian and diagonal integrals.
            q2 = M * (beta - levels)
            assert np.min(abs(q2)) > 1e-8
            plus = scale**2 * (A / 2) * (1 + np.sinc(2 * A * q / np.pi).real)
            minus = scale**2 * (A / 2) * (1 - np.sinc(2 * A * q / np.pi).real)
            norm, gradient = (minus / q2, plus) if parity else (plus, q2 * minus)
            wronskian = np.outer(value, deriv) - np.outer(deriv, value)
            overlaps = wronskian / (np.subtract.outer(q2, q2) + np.eye(5))
            np.fill_diagonal(overlaps, norm)
            rho = (basis * coeff) @ overlaps @ (basis * coeff).T
            mass = np.trace(rho) + tail.sum()
            kinetic = (gradient @ coeff**2 + decay**2 @ tail) / (M * mass)
            number = N @ (rho.diagonal() + tail) / mass
            interaction = np.sum(potential * rho) / mass
            assert abs(beta - kinetic + DELTA * number - interaction) < 1e-11
            assert abs(2 * kinetic + A * (face @ potential @ face) / mass) < 1e-10
            modes.append((beta, parity, kinetic, number, interaction))
    return sorted(modes)


def _phase_bound(beta, level, outside, upper):
    """Rational upper or lower bound for the scalar well phase divided by pi."""
    def root(x):
        assert x > 0
        return F(isqrt((x.numerator * 10**18) // x.denominator) + int(upper), 10**9)

    q = root(20 * (beta - level))
    z = root((beta - level) / (outside - beta))
    shift = F(0)
    if z > F(1, 2):
        z = (z - 1) / (z + 1)
        shift = F(1, 2)
    assert abs(z) <= F(1, 2)
    angle = sum((-1)**i * z**(2*i+1) / (2*i+1) for i in range(6))
    angle += (1 if upper else -1) * abs(z)**13 / 13
    numerator = F(97, 10) * q + 2 * angle
    assert numerator > 0
    return shift + numerator / F(31415926 if upper else 31415927, 10**7)


def certify(s, ell):
    """Check isolated intervals, counts and gaps with rational arithmetic.

    Floating-point calculations only propose endpoints for the checks.
    """
    levels, _, _ = _slab(s, ell)
    s, ell = F(s), F(ell)

    def polynomial(x):
        # Characteristic polynomial of eight times the interior matrix.
        return (x*(x+2)**2*(x+1)**2 - 128*(x+2)**2*(x+1) - 128*x*(x+1)*(x+2)
                - 64*ell**2*x*(x+1)**2 + 128**2*(1-s**2)*(x+2) + 8192*ell**2*(x+1))

    def endpoint(x, direction, denominator):
        return F(round(float(x)*denominator) + direction, denominator)

    boxes = [(endpoint(x, -1, 10**8), endpoint(x, 1, 10**8)) for x in levels]
    previous = -F(103, 20)
    for lo, hi in boxes:
        assert previous < lo < hi and polynomial(8*lo) * polynomial(8*hi) < 0
        previous = hi
    assert len(boxes) == 5

    def counts(beta, sharpen=False):
        even = odd = 0
        for i, (lo, hi) in enumerate(boxes):
            if beta < lo:
                continue
            assert beta > hi
            outside = -F(1, 4)
            if sharpen:
                outside = -F(9, 50) if i == 1 else -F(1)
            lower = _phase_bound(beta, hi, F(0), False)
            upper = _phase_bound(beta, lo, outside, True)
            n = int(lower)
            assert n < lower <= upper < n + 1
            even += (n + 1) // 2
            odd += n // 2
        return [even, odd]

    proposed = sorted((endpoint(l, -1, 40000), endpoint(r, 1, 40000), p)
                      for p in (0, 1) for l, r in _brackets(levels, p))
    seen = [0, 0]
    prior = [-F(103, 20)] * 2
    for lo, hi, parity in proposed:
        assert lo > max(prior) + F(15, 10000) and lo > prior[parity] + F(1, 100)
        assert lo < hi < -F(1103, 1000)
        assert hi < -F(1128, 1000) or lo > -F(1122, 1000)
        assert counts(lo) == seen
        seen[parity] += 1
        assert counts(hi) == seen
        prior[parity] = hi
    assert counts(-F(1097, 1000)) == seen
    assert proposed[0][2] == proposed[2][2] == 0
    assert proposed[2][1] - proposed[0][0] < F(396, 10000)
    assert proposed[2][1] < -F(12, 10)
    if (s, ell) == (F(1, 4), 0):
        # A sharper lower exterior comparison resolves the top broad edge.
        lo, hi = boxes[1]
        assert hi < -1
        assert -F(3, 8) < hi*(hi + F(1, 8)) - 2 < lo*(lo + F(1, 8)) - 2 < 0
        assert F(41, 50) * (F(9, 25)/F(3, 4) + F(16, 25)/F(7, 8)) < 1
        cut = -F(11049, 10000)
        assert proposed[-1][0] < cut < proposed[-1][1]
        assert counts(cut, sharpen=True) == [9, 8] and seen == [10, 8]
        proposed[-1] = (cut, *proposed[-1][1:])
    for cutoff in (-F(1145, 1000), -F(1105, 1000)):
        assert all(hi < cutoff - F(1, 10000) or lo >= cutoff + F(1, 10000)
                   for lo, hi, _ in proposed)
    return proposed


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print('s ell beta parity kinetic N V')
    for overlap in (.75, .25):
        for redirection in (0, 1):
            bounds = certify(overlap, redirection)
            counts = [sum(hi < cutoff and p == parity for lo, hi, p in bounds)
                      for cutoff in (-F(9, 8), -F(11, 10)) for parity in (0, 1)]
            counts.extend(sum(hi < cutoff for lo, hi, p in bounds)
                          for cutoff in (-F(1145, 1000), -F(1105, 1000)))
            expected = {(.75, 0): [7, 6, 7, 6, 13, 13], (.75, 1): [7, 7, 7, 7, 14, 14],
                        (.25, 0): [9, 8, 10, 8, 16, 17], (.25, 1): [11, 9, 11, 10, 20, 21]}
            assert counts == expected[overlap, redirection]
            for (lo, hi, parity), (b, p, t, n, v) in zip(
                    bounds, states(overlap, redirection), strict=True):
                assert parity == p and lo < b < hi
                print(f'{overlap} {redirection} {b:.14f} {p} {t:.14f} {n:.14f} {v:.14f}')
