"""Signed vacuum diagrams at flat resonance. See diagrams.md.

Only small orders are needed. We enumerate pairings directly to avoid
assuming a rate law or an independent-donor approximation.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, factorial, prod


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def minus_labels(p, b):
    """For each minus vertex, relabel its plus partner by its narrow partner."""
    inv = inverse(b)
    return tuple(inv[j] for j in p)


def connected(w, a):
    seen = {0}
    for _ in w:
        seen |= {p[i] for i in seen for p in (w, a)}
    return len(seen) == len(w)


@lru_cache(None)
def graphs(s, case):
    """Collect signed graphs with the narrow matching labeled as identity."""
    perms = tuple(permutations(range(s)))
    terms = Counter()
    disconnected = Counter()
    for left in combinations(range(2*s), s):
        # 'left' contains daughter annihilation vertices in word order.
        right = tuple(i for i in range(2*s) if i not in left)
        vac = [p for p in perms if all(left[i] < right[j] for i, j in enumerate(p))]
        # If l other insertions came on the left, the root is now at l.
        # [A,Nc] = -A and [A*,Nc] = A*. Include i^(2s).
        side = sum(comb(2*s-1, l)*(-1)**(2*s-1-l+s)*(1 if l in left else -1)
                   for l in range(2*s))
        for b, c, a in product(vac, vac, perms):
            # Fermion slots within a minus vertex are a*, c. In a plus, c*, a.
            arcs = [(2*left[i]+1, 2*right[j]) for i, j in enumerate(c)]
            arcs += [tuple(sorted((2*left[i], 2*right[j]+1))) for i, j in enumerate(a)]
            crossings = sum(x < u < y < v or u < x < v < y
                            for (x, y), (u, v) in combinations(arcs, 2))
            weight = side*(-1)**crossings
            narrow, wide = (b, c) if case == 'B' else (c, b)
            w, donor = minus_labels(wide, narrow), minus_labels(a, narrow)
            particles = {i for i, j in enumerate(a) if left[i] < right[j]}
            holes = sorted(set(range(s))-particles)
            # Sum the inclusion-exclusion expansion of each donor (1-f_q).
            for count in range(len(holes)+1):
                for subset in combinations(holes, count):
                    occ = tuple(sorted(particles.union(subset)))
                    # A side flip may reorder minus labels. Sum in one canonical
                    # labeling so disconnected diagrams cancel explicitly.
                    key = min((tuple(r[w[i]] for i in inverse(r)),
                               tuple(r[donor[i]] for i in inverse(r)),
                               tuple(sorted(r[i] for i in occ))) for r in perms)
                    table = terms if connected(w, donor) else disconnected
                    table[key] += weight*(-1)**count
    assert all(v == 0 for v in disconnected.values())
    return {key: v for key, v in terms.items() if v}


def cycles(w, donor, occ):
    # A cycle advances from i to donor^{-1}(wide(i)).
    seen, result = set(), []
    inv = inverse(donor)
    for start in occ:
        if start in seen:
            continue
        loop = []
        i = start
        while i not in seen:
            loop.append(i)
            seen.add(i)
            i = inv[w[i]]
        assert i == start
        result.append(loop)
    assert len(seen) == len(w)
    return result


@lru_cache(None)
def axis(m, w, donor, occ):
    """One-axis sum. Each enforced occupation is a box indicator only."""
    assert m % 4 == 0
    s = len(w)
    loops = cycles(w, donor, occ)
    total = 0
    for k in product(range(1-m//4, m//4), repeat=s):
        shifts = [k[w[i]]-k[i] for i in range(s)]
        if any(sum(shifts[i] for i in loop) for loop in loops):
            continue
        z = prod(4*m-16*abs(j) for j in k)
        for loop in loops:
            subtotal = 0
            for q in range(-m//2, m//2):
                term = 1
                for i in loop:
                    if i in occ and not -m//2 <= q < m//2:
                        term = 0
                        break
                    term *= min(m, max(0, 2*m-2*abs(q)))
                    term *= min(3*m, max(0, 6*m-4*abs(q-k[i])))
                    q += shifts[i]
                subtotal += term
            z *= subtotal
        total += z
    # Integer weights use denominators m (donor), m (narrow) and 3m (wide).
    return F(total, (3*m**3)**s*m**(s+1))


def coefficient(m, case, s, filling, dim):
    return sum(mult*axis(m, w, a, occ)**dim*filling**(len(occ)-1)
               for (w, a, occ), mult in graphs(s, case).items())/factorial(2*s)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    # Compare the one-axis sums to independent occupation-basis evolution.
    # Unnormalized total means at m=8, f=1/2 from fock.py.
    for case, expected in [('B', F(-3889, 2560)), ('F', F(20743, 23040))]:
        sixth = 4*coefficient(8, case, 3, F(1, 2), 1)
        assert sixth == expected
    print('m  case  coefficient of t^4   coefficient of t^6   sixth (decimal)')
    for m in (4, 8, 12, 16):
        d = (F(8, 3)+F(64, 3*m*m))**3-(F(53, 60)+F(4, 3*m*m)+F(128, 15*m**4))**3
        for case, sign in [('B', 1), ('F', -1)]:
            c2, c4, c6 = [coefficient(m, case, s, F(1, 4), 3) for s in (1, 2, 3)]
            assert c2 == 1 and c4 == (sign*d/4-1)/3
            if m == 4:
                # Binomial moments E[n], E[n^2], E[n^3] = 16, 268, 4678.
                assert c6 == F(2*4678-(26*(268-16) if case == 'B' else 0), 45*16)
            print(m, case, c4, c6, float(c6))


if __name__ == '__main__':
    main()
