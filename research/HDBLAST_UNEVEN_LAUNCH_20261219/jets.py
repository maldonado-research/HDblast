"""Exact integer checks of angular frame terms in curvature.md.

The inputs are formal jets, not solutions of Einstein's equations. Vary
the symmetric jump, its derivatives, and the unknown transverse derivative
independently. No TF or transport equation is assumed by these slot tests.
"""
from itertools import product

K, L = 0, 1
SCREEN = (2, 3, 4)


def check(alpha, beta, dalpha, seed, slope, transverse):
    def value(i, j, p=None):
        i, j = sorted((i, j))
        return seed + 7 * i - 5 * j if p is None else slope * (i + p) - j + 2 * p

    def jump(slots, along=None):
        """Only [R_{L i L j}] and its permutations can be nonzero."""
        def pair(a, b):
            if a == L and b in SCREEN:
                return b, 1
            if b == L and a in SCREEN:
                return a, -1
            return 0, 0

        i, x = pair(*slots[:2])
        j, y = pair(*slots[2:])
        return x * y * value(i, j, along)

    def connection(p, v, differentiated=False):
        # When differentiating along K only the angular coefficients change.
        # The derivative of beta drops out. Use an arbitrary nonzero value.
        a, b = (dalpha, -9) if differentiated else (alpha, beta)
        if p == K:
            return ()
        assert p in SCREEN
        if v == K:
            return ((2 * a, p),)
        if v == L:
            return ((2 * b, p),)
        if v == p:
            return ((a, L), (b, K))
        return ()

    def corrections(p, slots, tensor, differentiated=False):
        return sum(
            coeff * tensor(slots[:s] + (w,) + slots[s + 1:])
            for s, v in enumerate(slots)
            for coeff, w in connection(p, v, differentiated)
        )

    def first(components):
        p, *indices = components
        slots = tuple(indices)
        if p == L:
            assert slots == (K, L, K, L)
            return transverse  # undetermined transverse derivative
        return jump(slots, p) - corrections(p, slots, jump)

    def mixed(p, q, slots):
        # On the tested slots the undifferentiated component jump vanishes,
        # so the raw second component derivative of that jump is zero.
        assert jump(slots) == 0
        if p == K:
            return (-corrections(q, slots, jump, differentiated=True)
                    - corrections(q, slots, lambda s: jump(s, K)))
        if q == K:
            assert jump(slots, K) == 0
        else:
            # The first angular component derivative is identically zero
            # here, including the angular connection terms.
            assert slots == (K, L, K, L)
            assert first((q,) + slots) == 0
        return -corrections(p, (q,) + slots, first)

    for i, j in product(SCREEN, repeat=2):
        h = value(i, j)
        dh = value(i, j, K)
        tr = sum(value(a, a) for a in SCREEN)
        assert sum(first((a, L, i, a, j)) for a in SCREEN) == -2 * alpha * h
        assert sum(first((i, a, L, a, j)) for a in SCREEN) == alpha * (h - (i == j) * tr)
        assert first((i, L, K, L, j)) == -2 * alpha * h
        assert first((i, K, L, K, j)) == 0
        assert mixed(K, j, (L, i, K, L)) == 2 * (dalpha * h + alpha * dh)
        assert mixed(i, K, (K, L, L, j)) == 2 * alpha * dh - 4 * alpha**2 * h
        assert mixed(i, j, (K, L, K, L)) == 8 * alpha**2 * h - alpha * (i == j) * transverse


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cases = list(product((-3, 0, 2), (-2, 1), (0, 5), (-7, 1, 11), (-4, 3), (-1, 8)))
    for inputs in cases:
        check(*inputs)
    print(f"Angular frame and Hessian slot checks passed for {len(cases)} integer cases.")
