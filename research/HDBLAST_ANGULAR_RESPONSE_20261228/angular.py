"""Exact ranks of the diagonal two-jet test on S^3. Standard library only."""
from collections import defaultdict
from itertools import combinations_with_replacement
from math import factorial, gcd


def harmonics(k):
    # Coefficients of (a + u b + v c + u v d)^k, keyed by exponents of u,v.
    out = defaultdict(dict)
    for a in range(k + 1):
        for b in range(k-a + 1):
            for c in range(k-a-b + 1):
                d = k-a-b-c
                m = (a,b,c,d)
                weight = factorial(k)
                for power in m:
                    weight //= factorial(power)
                out[b+d,c+d][m] = weight
    assert len(out) == (k+1)**2
    for p in out.values():
        lap = defaultdict(int)
        for m,coef in p.items():
            for i,j,sign in [(0,3,1),(1,2,-1)]:
                r = list(m)
                r[i] -= 1
                r[j] -= 1
                lap[tuple(r)] += sign * m[i] * m[j] * coef
        assert not any(lap.values())
    return out


def jet(p, q, order):
    # K(x,y)=p(x)q(y). Take the top required y derivatives. Then set y=x.
    row = defaultdict(int)
    for deriv in combinations_with_replacement(range(4), order):
        for m,w in q.items():
            n = list(m)
            for i in deriv:
                w *= n[i]
                n[i] -= 1
            if w:
                for h,v in p.items():
                    key = deriv,tuple(n[i]+h[i] for i in range(4))
                    row[key] += v*w
    return dict(row)


def rank(rows):
    # Integer elimination with gcd rescaling. No modular or floating point test.
    pivots = {}
    for row in rows:
        while row:
            col = min(row)
            if col not in pivots:
                pivots[col] = row
                break
            ref = pivots[col]
            a,b = ref[col],row[col]
            updated = {k: a*row.get(k,0) - b*ref.get(k,0) for k in row.keys() | ref.keys()}
            if not any(updated.values()):
                break
            g = gcd(*updated.values())
            row = {k:v//g for k,v in updated.items() if v}
    return len(pivots)


def study(ell):
    source = harmonics(7)
    pattern = harmonics(ell)
    blocks = defaultdict(list)
    for (a,b),p in source.items():
        for (c,d),q in pattern.items():
            blocks[a+c,b+d].append(jet(p,q,min(2,ell)))
    support = set()
    total = 0
    for rows in blocks.values():
        # Check block independence directly in the polynomial coefficient basis.
        cols = set().union(*rows)
        assert cols.isdisjoint(support)
        support.update(cols)
        total += rank(rows)
    dim = 64*(ell+1)**2
    assert sum(map(len,blocks.values())) == dim
    predicted = sum((8-ell+2*i)*(8-ell+2*j)
                    for i in range(ell+1) for j in range(ell+1) if abs(i-j)>=3)
    assert dim-total == predicted
    return dim,total,predicted


if __name__ == '__main__':
    print('Degree    Dimension    Rank    Kernel')
    count = 0
    for ell in range(8):
        dim,r,nullity = study(ell)
        print(f'{ell:6} {dim:12} {r:7} {nullity:9}')
        if ell < 7:
            count += nullity
    assert count == 2050
    print(count, 'negative directions below degree 7 in the diagonal two-jet kernel')
