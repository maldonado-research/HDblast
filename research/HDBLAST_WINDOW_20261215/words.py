"""Absolute commutator counts and box-independent Taylor error bounds.

Run python3 -I -B words.py. Standard library only. All decision arithmetic
uses integers or fractions. Coefficients are stored as a+b*sqrt(27).
For the flat resonant examples with the stated constants and independent
quartic floor, this checks |error|/(f V) <= |t|^6 P(t), where the
coefficient indexed by i in P multiplies t^(2i).
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

# A,B,C denote creation, a,b,c annihilation. In [H,field] the opposite
# vertex contracts the indicated field, leaving the two listed operators.
# Signs and phases are discarded before summing absolute bounds.
REPLACE = {'a': 'bc', 'b': 'Ca', 'c': 'Ba',
           'A': 'CB', 'B': 'Ac', 'C': 'Ab'}
START = ('CBa', 'Abc')
FILL = F(1, 4)
BA = F(27, 8)
BW = F(729, 64)
BN = F(1)
J2 = 27                    # J_a^2 = J_w^2
JN = 64
FLOOR = F(377, 324)


@lru_cache(None)
def matchings(bosons):
    """Entry j counts partial matchings of j earlier b's with later B's."""
    counts = [1]
    seen = 0
    for label in bosons:
        if label == 'b':
            seen += 1
        else:
            assert label == 'B'
            before = counts.copy()
            if seen >= len(counts):
                counts.append(0)
            for j, val in enumerate(before):
                if seen > j:
                    counts[j+1] += (seen-j)*val
    return tuple(counts)


def paths(n):
    """Enumerate each ordered path separately, including equal final words."""
    def visit(word, edges):
        if len(word) == n+2:
            yield word, edges
            return
        for i, label in enumerate(word):
            yield from visit(word[:i]+REPLACE[label]+word[i+1:], edges+label.lower())
    for start in START:
        yield from visit(start, '')


def histogram(n):
    """Keys are edge counts in order a,b,c followed by the CCR pair count."""
    hist = Counter()
    for word, edges in paths(n):
        e = tuple(edges.count(a) for a in 'abc')
        assert tuple(word.lower().count(a) for a in 'abc') == tuple(n-2*z for z in e)
        bosons = ''.join(label for label in word if label in 'bB')
        for j, count in enumerate(matchings(bosons)):
            hist[e+(j,)] += count
    assert sum(c for key, c in hist.items() if key[-1] == 0) == factorial(n+1)
    return hist


def combine(left, right, orders):
    """Multiply normal-ordered count polynomials with interleaving weight.

    Keys record the three tree edge counts, then unpaired creators,
    unpaired annihilators and CCR pairs. The two subtrees occupy consecutive
    positions even when the times of their expansions are interleaved.
    """
    out = Counter()
    for (a, b, c, u, v, j), p in left.items():
        for (d, e, f, w, z, l), q in right.items():
            for m in range(min(v, w)+1):
                ways = comb(v, m)*comb(w, m)*factorial(m)
                key = (a+d, b+e, c+f, u+w-m, v+z-m, j+l+m)
                out[key] += p*q*orders*ways
    return out


@lru_cache(None)
def forest(labels, steps):
    """Independent recursion by first split, not by successive word paths.

    Only terminal leaves are normal ordered. Lowercase b on the left can
    pair with uppercase B on the right, never the other way around.
    """
    if len(labels) > 1:
        out = Counter()
        for count in range(steps+1):
            left = forest(labels[0], count)
            right = forest(labels[1:], steps-count)
            out.update(combine(left, right, comb(steps, count)))
        return out
    if not steps:
        return Counter({(0, 0, 0, int(labels == 'B'), int(labels == 'b'), 0): 1})
    edge = 'abc'.index(labels.lower())
    out = Counter()
    for state, ways in forest(REPLACE[labels], steps-1).items():
        key = list(state)
        key[edge] += 1
        out[tuple(key)] += ways
    return out


def compressed(n):
    """Compute the same histogram without visiting (n+1)! full paths."""
    hist = Counter()
    for root in START:
        for (a, b, c, u, v, j), ways in forest(root, n-1).items():
            assert a+b+c == n-1 and u+v+2*j == n-2*b
            hist[(a, b, c, j)] += ways
    assert sum(c for key, c in hist.items() if key[-1] == 0) == factorial(n+1)
    return hist


def coefficients(n, hist, narrow_b, integrated=True):
    """Taylor remainder after order n-1, divided by f V and |t|^n.

    Each m remaining bosons contributes |s|^m at derivative time s.
    Integrating the Taylor kernel gives m!/(n+m)!. Using the endpoint
    supremum instead gives the looser 1/n! for every m.
    """
    assert n >= 2 and n % 2 == 0
    bb, bc = (BN, BW) if narrow_b else (BW, BN)
    jb2 = JN**2 if narrow_b else J2
    poly = [[F(0), F(0)] for _ in range(n//2+1)]
    for (ea, eb, ec, j), count in hist.items():
        en = eb if narrow_b else ec
        pairs, odd = divmod(n-1-en, 2)
        tree = JN**en * J2**pairs
        m = n-2*eb-2*j
        assert 0 <= m <= n
        local = BA**(n//2-ea)*bc**(n//2-ec)*bb**j*(jb2*BA*bc)**(m//2)
        factor = F(factorial(m), factorial(n+m)) if integrated else F(1, factorial(n))
        poly[m//2][odd] += count*tree*local*factor/FILL
    return tuple(map(tuple, poly))


def value(poly, t):
    """Evaluate the polynomial at rational t, retaining both components."""
    return tuple(sum(row[k]*t**(2*i) for i, row in enumerate(poly)) for k in range(2))


def certified(poly, t, floor=FLOOR):
    """True exactly when t^2 P(t) is strictly below the quartic floor."""
    a, b = value(poly, t)
    gap = floor-t*t*a
    assert b >= 0
    return gap > 0 and gap*gap > J2*(b*t*t)**2


def bracket(poly, scale=10**12, floor=FLOOR):
    """Consecutive grid points on opposite sides of the monotone test."""
    lo, hi = 0, scale
    assert certified(poly, F(lo), floor) and not certified(poly, F(1), floor)
    while hi-lo > 1:
        mid = (hi+lo)//2
        if certified(poly, F(mid, scale), floor):
            lo = mid
        else:
            hi = mid
    return lo, hi


def totals(hist, n):
    return [sum(c for k, c in hist.items() if k[-1] == j) for j in range(n//2+1)]


def main():
    n = 6
    hist = histogram(n)
    assert matchings('BBbb') == (1,)
    assert matchings('bbBB') == (1, 4, 2)
    assert matchings('bBbB') == (1, 3, 1)
    assert hist == compressed(n)
    assert totals(hist, n) == [5040, 4656, 768, 32]
    assert totals(compressed(8), 8) == [362880, 519840, 154048, 10400, 128]
    print('Partial matchings by number of CCR contractions', totals(hist, n))
    time = F(733, 10**8)
    for narrow_b in (True, False):
        poly = coefficients(n, hist, narrow_b)
        sup = coefficients(n, hist, narrow_b, integrated=False)
        assert all(0 <= val <= top for row, cap in zip(poly, sup)
                   for val, top in zip(row, cap))
        assert certified(poly, time) and certified(sup, time)
        print('Narrow boson' if narrow_b else 'Narrow fermion')
        print('Power, rational part, multiplier of sqrt(27)')
        for i, (a, b) in enumerate(poly):
            print(2*i, a, b)
        first = 7706967 if narrow_b else 7330428
        second = 7706962 if narrow_b else 7330428
        assert bracket(poly) == (first, first+1)
        assert bracket(sup) == (second, second+1)
        print('Integrated and supremum brackets in units 1e-12')
        print(bracket(poly), bracket(sup))
    print('Both bounds give |error|/(f V) <', FLOOR,
          '* |t|^4 for 0 < |t| <=', time)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
