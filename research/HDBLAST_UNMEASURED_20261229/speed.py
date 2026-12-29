"""Check finite-cutoff area floors and global parity tests using standard Python."""
import argparse
import csv
import io
from collections import defaultdict
from fractions import Fraction as R
from functools import lru_cache
from math import asin, comb, exp, factorial, isqrt, prod, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
CUTS = (3, 4, 5, 6, 7, 8, 12)


def wick(m, cheb):
    # Store powers of z, or Chebyshev polynomials U_j. Work with 2F.
    def mul(a, b):
        out = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                for k in range(min(i, j) + 1 if cheb else 1):
                    out[i + j - 2*k] += x*y
        return out

    def avg(p):
        if cheb:
            return R(p[0])
        return sum(R(x*comb(i, i//2), 2**i*(1+i//2))
                   for i, x in enumerate(p) if i % 2 == 0)

    u = [[1], [0, 2]]
    for _ in range(2, m):
        t = mul([0, 2], u[-1])
        for j, x in enumerate(u[-2]):
            t[j] -= x
        u.append(t)
    f = [1]*m if cheb else [sum(t[i] for t in u if i < len(t)) for i in range(m)]
    z = [0, 1]  # U1 = 2z in Chebyshev mode
    h = 2 if cheb else 1
    f2 = mul(f, f)
    a = avg(f2) / 4
    b = avg(mul(mul(f2, f), z)) / (8*h)
    c = avg(mul(f2, mul(z, z))) / (4*h*h)
    d = avg(mul(f2, f2)) / 16
    assert a == R(m, 4)
    return (36*a, 48*b+144*c, 24*d+48*b+36*a)


def cartesian():
    # Independent norm check with 14 scaled commuting creators and coordinates u.
    # One-particle metric (2, 1^4, 2/h).  Level three uses squared matrix norms h.
    h = (12, 6, 2) + (2,)*6
    metric = (2,) + (1,)*4 + tuple(R(2, x) for x in h)
    # Each key is a sorted creator word and a sorted coordinate word.
    b = {((i+1,), (i,)): 1 for i in range(4)}
    c = {((0,), ()): R(1, 2), **b}
    for j in range(3):
        for i in range(j, 4):
            c[((5+j,), (i, i))] = 3-j if i == j else -1
    for k, ij in enumerate((i, j) for j in range(4) for i in range(j)):
        c[((8+k,), ij)] = 2

    def product(p, q):
        out = defaultdict(int)
        for (x, i), a in p.items():
            for (y, j), d in q.items():
                out[tuple(sorted(x+y)), tuple(sorted(i+j))] += a*d
        return out

    def angular(p):
        out = defaultdict(int)
        for (x, u), v in p.items():
            if u[::2] != u[1::2]:
                continue
            moment = R(prod(prod(range(1, u.count(i), 2)) for i in set(u)),
                       prod(range(4, 4+len(u), 2)))
            out[x] += moment*v
        return out

    def norm(p):
        return sum(x*x*prod(factorial(w.count(k))*metric[k]**w.count(k)
                          for k in set(w)) for w, x in p.items()) / 8

    phi = product(c, c)
    two = {w: 12*x for w, x in angular(phi).items()}
    assert sum(two[(i, i)] for i in range(1, 5))/4 == 3
    phi = product(phi, c)
    four = {w: 8*x for w, x in angular(product(phi, b)).items()}
    six = defaultdict(int)
    for w, x in angular(product(phi, c)).items():
        for i in range(1, 5):
            six[tuple(sorted(w+(i, i)))] += x
    return norm(two), norm(four), norm(six)


def roots(y):
    scale = 10**24
    i = isqrt(y.numerator * scale**2 // y.denominator)
    return R(i, scale), R(i+1, scale)


@lru_cache(None)
def angle(y):
    assert 0 <= y < R(1, 4)
    n = 20
    partial = sum(R(comb(2*k, k), 4**k*(2*k+1))*y**k for k in range(n))
    a, b = roots(y)
    return a*partial, b*(partial + y**n/(1-y))


def area(p, top, v2, target):
    lo = max(0, angle(p/top)[0] - angle(target/top)[1]) / roots(v2)[1]
    check = max(0, asin(sqrt(p/top)) - asin(sqrt(target/top))) / sqrt(v2)
    assert abs(check - float(lo)) < 1e-14
    return lo


def displaced_check():
    # D(beta)^dagger Pi D(beta) = D(-2 beta) Pi.
    # Number-state diagonal of D(-2 beta) is exp(-2I) L_n(4I).
    for q in (R(0), R(1, 5), R(1, 2), R(3, 4)):
        for intensity in (R(0), R(1, 16), R(1, 2), R(2)):
            a, b = R(0), R(1)
            value = R(0)
            x = 4*intensity
            for n in range(144):
                if n < 10:
                    assert b == sum(comb(n, j)*(-x)**j/factorial(j) for j in range(n+1))
                value += (1-q)*(-q)**n*b
                a, b = b, ((2*n+1-x)*b-n*a)/(n+1)
            r = (1-q)/(1+q)
            # The omitted parity expectation has magnitude <= q**144.
            assert q**144 < R(1, 10**17)
            assert abs(float(value)*exp(-2*intensity) - float(r)*exp(-2*r*intensity)) < 1e-15


def parity(top):
    mixed = (1-top)/2
    centered = (1-top)/(2-top)
    displaced = (3-top-roots(4+(1-top)**2)[1])/2
    s = displaced+top
    assert 0 < displaced < mixed < centered and s < 1
    assert 0 <= (1-s)/(2-s)-displaced < R(1, 10**22)
    return mixed, centered, displaced


def down(x):
    n = x*10**9
    a, b = divmod(n.numerator // n.denominator, 10**9)
    return f"{a}.{b:09d}"


def inputs():
    def records(name):
        with (HERE.parent / name).open(newline="", encoding="utf8") as source:
            yield from csv.DictReader(source)
    pops = {}
    for r in records("HDBLAST_BLOCKS_20261229/weights.csv"):
        if (r["t1"], r["t2"], r["t3"]) == ("0", "2", "0"):
            key = r["run"], r["stage"]
            assert key not in pops
            pops[key] = r["p"]
    tops = {}
    for r in records("HDBLAST_PROBE_20261229/release.csv"):
        if r["run"].endswith("_150"):
            key = r["run"][:-4], r["stage"]
            if key in pops:
                assert key not in tops and R(r["T"]) == R(3, 20)
                tops[key] = r["top"]
    assert tops.keys() == pops.keys() and len(pops) == 12
    for key in pops:
        yield key + (pops[key], tops[key])


def compute():
    displaced_check()
    v2 = {}
    for m in CUTS:
        parts = wick(m, True)
        assert parts == wick(m, False)
        if m == 3:
            assert parts == cartesian()
        v2[m] = sum(parts)-9
    assert v2[3] == 279
    out = io.StringIO()
    table = csv.writer(out, lineterminator="\n")
    table.writerow(("run", "stage", "p020", "top", "M", "v2", "area_exact",
                    "area_1pct", "global_mixture", "global_centered", "global_gaussian"))
    for run, stage, p, top in inputs():
        prob, lam = R(p), R(top)
        assert 0 < prob < lam < 1
        for m, v in v2.items():
            targets = ((0, R(1, 100)*(1+R(1024, 19683))) if m == 3
                       else (R(16, 729), R(16, 729)+R(1, 100)))
            floors = [area(prob, lam, v, t) for t in targets]
            assert floors[0] > floors[1] > 0
            table.writerow([run, stage, p, top, m, v, *map(down, floors+list(parity(lam)))])
    return out.getvalue()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = compute()
    file = HERE / "speed.csv"
    if parser.parse_args().write:
        file.write_text(data, encoding="utf8")
    assert file.read_text(encoding="utf8") == data
    print("Checked M=3 Cartesian norms, two Wick evaluations, 12 inputs and", len(data.splitlines())-1, "rows")
