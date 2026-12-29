"""Finite-time test of the local quartic. Run python3 -IB local.py [--write]."""
import cmath
import csv
import io
import sys
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, isqrt, pi, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
# Taylor lower bound for cos(.72), from the alternating series.
COS = sum((-1)**j * Q(18, 25)**(2*j)/factorial(2*j) for j in range(6))
assert COS > 0 and 6*COS**2 > Q(3391, 1000)


def coefficients(x, t, z):
    f = Q((x+1)*(z+9)*t*(t-2), 12)
    i = Q(x*z*(t+4)*(t+6), 12)
    j = Q((3*x+t+z)**2*(t+2)*(t+4), 4)
    gap = ((3*x-z)**2*(t+2)*(t+4) + 4*x*z*t*(t+10)
           + x*t*(6*t*t+120) + z*t*(2*t*t+8*t+24)
           + t*(t**3+6*t*t-28*t+72))
    assert 4*(j-12*(f+i)) == gap >= 0
    return f, i, j


# Independent checks. Use creation variables sqrt(2) a†, b_i†, sqrt(2/h) c_α†.
# Each tensor is an integer symmetric matrix divided by sqrt(h).
# At u=e_1, the field annihilator is ∂_a + ∂_b1 + ∂_c1 / 2 in these variables.
h = (12, 6, 2) + (2,)*6
metric = (2,) + (1,)*4 + tuple(Q(2, n) for n in h)
zero = (0,)*14


def add(s, *indices):
    p = list(s)
    for k in indices:
        p[k] += 1
    return tuple(p)


def radial(x, t, z):
    p = {(x,)+zero[1:]: 1}
    for k, powers in ((1, t//2), (5, z//2)):
        for _ in range(powers):
            q = defaultdict(int)
            for s, v in p.items():
                for i, w in enumerate((1,)*4 if k == 1 else h, k):
                    q[add(s, i, i)] += w*v
            p = q
    return p


def middle(x):
    p = {}
    s = (x,)+zero[1:]
    for k, diag in enumerate(((3,-1,-1,-1), (0,2,-1,-1), (0,0,1,-1)), 5):
        for i, w in enumerate(diag, 1):
            if w:
                p[add(s, k, i, i)] = w
    k = 8
    for i in range(1, 5):
        for j in range(i+1, 5):
            p[add(s, k, i, j)] = 2
            k += 1
    return p


def lower(p, times):
    for _ in range(times):
        q = defaultdict(int)
        for s, v in p.items():
            for k, w in ((0, 1), (1, 1), (5, Q(1, 2))):
                if s[k]:
                    r = list(s)
                    r[k] -= 1
                    q[tuple(r)] += v*s[k]*w
        p = q
    return p


def inner(p, q):
    return sum(p[s]*q[s]*prod(factorial(n)*m**n for n, m in zip(s, metric) if n)
               for s in p.keys() & q.keys())


def tenth():
    T = [[[] for _ in range(4)] for _ in range(4)]
    for k, diag in enumerate(((3,-1,-1,-1), (0,2,-1,-1), (0,0,1,-1)), 5):
        for i, w in enumerate(diag):
            if w:
                T[i][i].append((k,w))
    k = 8
    for i in range(4):
        for j in range(i+1,4):
            T[i][j].append((k,1))
            T[j][i].append((k,1))
            k += 1
    u = radial(0,2,2)
    v, w = defaultdict(int), defaultdict(int)
    for i,j,k in product(range(4),repeat=3):
        for a,s in T[i][j]:
            for b,t in T[j][k]:
                v[add(zero,1+i,1+k,a,b)] += s*t
                for c,r in T[k][i]:
                    w[add(zero,0,a,b,c)] += s*t*r
    for r in u:
        v[r] -= Q(u[r],4)
    p = [u,v,w]

    # These polynomials equal 2U, 2V, 4W in local.md.
    norm = [576, 144, 864]
    sq = [[100,16,0],[16,64,6],[0,6,81]]
    for i,j in product(range(3), repeat=2):
        assert inner(p[i], p[j]) == (norm[i] if i == j else 0)
        w = 6*inner(lower(p[i],2), lower(p[j],2))
        assert w >= 0 and w*w == sq[i][j]*norm[i]*norm[j]

    def cubic(x):
        assert (x-1)*(x*(x+1)-6)-16*x == x**3-23*x+6
        return x**3-23*x+6
    assert all(cubic(k) for k in (-6,-3,-2,-1,1,2,3,6))
    roots = []
    for a,b in ((-5,-4),(0,1),(4,5)):
        assert cubic(a)*cubic(b) < 0
        for _ in range(60):
            m = Q(a+b,2)
            if cubic(m)*cubic(a) < 0:
                b = m
            else:
                a = m
        roots.append(float(m))
    result = 96*abs(sum(cmath.exp(-2j*pi*r)/(3*r*r-23) for r in roots))**2
    assert abs(result - 0.28848093035491) < 1.e-12
    return result


def check_cartesian():
    # Squared normalized matrix elements of the number-changing term.
    for x, t, z in product(range(0, 6, 2), repeat=3):
        a, b = radial(x, t, z), radial(x, t+2, z)
        w = 4*inner(lower(b, 3), lower(a, 1))
        assert w >= 0 and w*w == coefficients(x,t,z)[2]*inner(a,a)*inner(b,b)
    for n in range(4, 32, 2):
        states = [radial(n-4,4,0), middle(n-3), radial(n-2,0,2)]
        norm = [inner(p,p) for p in states]
        lo = [lower(p,2) for p in states]
        d = (3*n*n-5*n+2)//2
        a, b = n-7, 3-n
        f2, g2 = 6*(n-3), 4*(n-2)
        for k, target in enumerate((d+a, d, d+b)):
            assert 6*inner(lo[k], lo[k]) == target*norm[k]
        for k, j, sq in ((0,1,f2), (1,2,g2), (0,2,0)):
            w = 6*inner(lo[k], lo[j])
            assert w >= 0 and w*w == sq*norm[k]*norm[j]
        for s in (-2, n-1, -n-1):
            assert s*(s-a)*(s-b)-f2*(s-b)-g2*(s-a) == 0


def read(name):
    with (HERE/name).open() as f:
        yield from csv.DictReader(f)


def down(q, digits=9):
    assert q >= 0
    n = 10**digits
    i, r = divmod(int(q*n), n)
    return f"{i}.{r:0{digits}d}"


def rows():
    data = defaultdict(dict)
    gram = defaultdict(dict)
    prior = {(r["run"][:-4], r["stage"]): Q(r["odd"])
             for r in read("../HDBLAST_PROBE_20261229/correlations.csv")
             if r["run"].endswith("_150")}
    for r in read("weights.csv"):
        x,t,z = (int(r[k]) for k in ("t1","t2","t3"))
        key = r["run"], r["stage"]
        assert all(n >= 0 and n%2 == 0 for n in (x,t,z))
        p = data[key]
        assert (x,t,z) not in p and Q(r["p"]) >= 0 and x+t+z <= 60
        p[x,t,z] = Q(r["p"])
    for r in read("cross.csv"):
        n,e,x,y = (int(r[k]) for k in ("N","E","left","right"))
        if y == x+2:
            g = gram[r["run"],r["stage"]]
            key = x, 3*n-e-2*x, e-2*n+x
            assert key not in g
            g[key] = Q(r["re"]), Q(r["im"])
    assert data.keys() == gram.keys() and len(data) == 12
    for key, p in sorted(data.items()):
        assert len(p) == comb(33,3)
        extra = sum(w*coefficients(*s)[2] for s,w in p.items() if sum(s) > 30)
        p = {s:w for s,w in p.items() if sum(s) <= 30}
        assert len(p) == comb(18,3)
        g = gram[key]
        assert set(g) == {s for s in p if s[1] >= 4}
        resonant = leakage = cross_lo = cross_hi = 0
        for (x,t,z), w in p.items():
            f, i, j = coefficients(x,t,z)
            resonant += (f+i)*w
            leakage += j*w
            if t < 4:
                continue
            re, im = g[x,t,z]
            y = (x+2,t-4,z+2)
            assert re*re+im*im <= w*p[y]
            # Bound sqrt(F_left I_right) by integer square root.
            num = f*coefficients(*y)[1]
            scale = 10**18
            m = isqrt(int(num*scale**2))
            assert Q(m,scale)**2 <= num < Q(m+1,scale)**2
            limits = [2*re*Q(m+k,scale) for k in (0,1)]
            cross_lo += min(limits)
            cross_hi += max(limits)
        re, im = g[0,4,0]
        det = p[0,4,0]*p[2,0,2]-re*re-im*im
        assert det > 0 and 0 < resonant+cross_lo <= resonant+cross_hi
        low = COS**2*leakage
        ratio = low/(resonant+cross_hi)
        assert ratio > Q(151,10)
        assert p[0,2,2] > Q(3,100)
        low60 = COS**2*(leakage+extra)
        assert prior[key] > resonant+cross_hi and low60/prior[key] > Q(1512,100)
        yield (key[0], key[1], down(sum(p.values())), down(resonant),
               down(resonant+cross_lo), down(leakage), down(low),
               down(ratio), down(det,16), down(p[0,2,2]),
               down(low60), down(prior[key]), down(low60/prior[key]))


if __name__ == "__main__":
    assert __debug__
    check_cartesian()
    print("N=4, E=10 at area 2 pi, conditional odd probability", tenth())
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow("run stage mass FplusI odd J leakage_min ratio_min det4 p022 leakage_min60 odd_prior ratio_min_prior".split())
    writer.writerows(rows())
    path = HERE/"local.csv"
    if "--write" in sys.argv:
        path.write_text(out.getvalue())
    assert path.read_text() == out.getvalue()
    print("Local quartic checks passed for 27 pair matrix elements, 15 resonant blocks and 12 preparations")
