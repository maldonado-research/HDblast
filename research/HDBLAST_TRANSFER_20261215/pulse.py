"""Rational certificates for the sin-squared pulse in pulse.md.

Run python3 -I -B pulse.py. No data files. Floats only in the display.
"""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

N = 32                      # nodes on each quarter-cycle
D = 8*N                     # frequency denominator
M = 10**80
ROUND = 10**60
ERR = F(1, 10**21)
DER = F(1, 10**18)          # derivative in local coordinates


def tau_floor():
    """Machin formula with alternating-series brackets for 2 pi."""
    def part(d):
        lower = sum(F((-1)**k, (2*k+1)*d**(2*k+1)) for k in range(64))
        return lower, lower + F(1, 129*d**129)
    a, b = part(5)
    c, d = part(239)
    lo, hi = 32*a-8*d, 32*b-8*c
    assert 6 < lo < hi < F(44, 7)
    assert int(M*lo) == int(M*hi)
    return int(M*lo)


TAU = F(tau_floor(), M)
G = {-D: F(-1, 4), 0: F(1, 2), D: F(-1, 4)}


@lru_cache(None)
def phase(j):
    """Real and imaginary parts of exp(2 pi i j/D) by integer Horner."""
    assert 0 <= j < D
    j = j-D if 2*j > D else j
    x = int(TAU*M)*j
    a, b = M, 0
    for k in range(100, 0, -1):
        a, b = M - (b*x)//(M*D*k), (a*x)//(M*D*k)
    return F(a, M), F(b, M)


def product(u, v):
    out = defaultdict(F)
    for j, a in u.items():
        for k, b in v.items():
            out[j+k] += a*b
    return out


@lru_cache(None)
def integral(j):
    """Integral of an exponential with frequency j/D on [0,1]."""
    if not j:
        return F(1), F(0)
    a, b = phase(j % D)
    r = D/(TAU*j)
    return b*r, (1-a)*r


def triangle(p, q):
    """Integral of exp(2 pi i(p r+q v)/D) on 0<r<v<1."""
    if p:
        a, b = integral(p+q)
        x, y = integral(q)
        r = D/(TAU*p)
    elif q:
        a, b = phase(q % D)
        x, y = integral(q)
        r = D/(TAU*q)
    else:
        return F(1, 2), F(0)
    return (b-y)*r, (x-a)*r


def sample(j):
    """Approximate K(j/D) by exact rational operations on approximate phases."""
    assert j % 2
    L = {j+k: a*D/(j+k) for k, a in G.items()}
    L[0] = -sum(L.values())
    P = product(G, product(L, L))
    B = product(G, {-k: a for k, a in L.items()})
    lr = li = ar = ai = br = bi = F(0)
    for k, c in L.items():
        x, y = phase(k % D)
        lr += c*x
        li += c*y
    for p, cp in P.items():
        x, y = integral(p)
        ar += cp*x
        ai += cp*y
        for q, cq in B.items():
            x, y = triangle(p, q)
            br += cp*cq*x
            bi += cp*cq*y
    value = (ar**2+ai**2-2*(lr*br+li*bi))/TAU**4
    return round(value*ROUND)


def check_budget():
    """Absolute sample, interpolation and first derivative errors."""
    assert F(22, 7)**101/factorial(101) < F(1, M)
    delta = F(1, 10**76)
    assert F(1000, M) < delta
    assert 1000*(2*D)**4*D**2*delta + F(1, ROUND) < F(1, 10**52)
    # Tail of the interpolation identity and input noise in its Lagrange sum.
    tail = F(22, 7)**N/(2880*factorial(N))
    noise = F((2*N)**(N-1), factorial(N-1)*10**52)
    assert tail + noise < ERR
    assert (N+4)*tail + (N-1)*noise < DER


def matrix():
    """Map degree N-1 interpolation data to Bernstein coefficients."""
    columns = []
    for j in range(N):
        c, den = [1], 1
        for k in range(N):
            if k == j:
                continue
            c = [2*N*x-(2*k+1)*y for x, y in zip([0]+c, c+[0])]
            den *= 2*(j-k)
        columns.append([sum(F(c[h]*comb(i, h), den*comb(N-1, h))
                            for h in range(i+1)) for i in range(N)])
    return tuple(zip(*columns))


def segment(m, change):
    values = [sample(2*(m*N+j)+1) for j in range(N)]
    return [sum(a*b for a, b in zip(row, values))/ROUND for row in change]


def split(c):
    """Bisect a Bernstein interval by de Casteljau."""
    left, right = [], []
    while c:
        left.append(c[0])
        right.append(c[-1])
        c = [(x+y)/2 for x, y in zip(c, c[1:])]
    return left, right[::-1]


def isolate(c, m, roots, depth=0, index=0):
    if min(c) > ERR or max(c) < -ERR:
        return
    scale = 2**depth
    if depth >= 28:
        deriv = [(N-1)*scale*(y-x) for x, y in zip(c, c[1:])]
        assert min(deriv) > DER or max(deriv) < -DER
        assert c[0]*c[-1] < 0 and min(abs(c[0]), abs(c[-1])) > ERR
        left = F(m*scale+index, 4*scale)
        roots.append((left, left+F(1, 4*scale)))
        return
    for side, half in enumerate(split(c)):
        isolate(half, m, roots, depth+1, 2*index+side)


def average(curve, a, b, power):
    """Uniform average on [a/4,b/4], optional sixth-power duration weight."""
    mid = F(a+b, 8)
    ans = F(0)
    for m in range(a, b):
        for j, coeff in enumerate(curve[m]):
            # Integral of t^k B_{j,N-1}(t) on [0,1], via beta integrals.
            for k in range(power+1):
                ans += coeff*comb(power, k)*m**(power-k)*F(
                    comb(j+k, k), N*comb(N+k, k))
    return ans/((b-a)*(4*mid)**power)


def tail(ratio):
    """Error after division by (gamma T)^6, ratio=abs(gamma) T / t_max."""
    assert 0 < ratio <= 2
    return F('0.004068')*(ratio/2)**2/64


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_budget()
    change = matrix()
    curve = [segment(m, change) for m in range(16)]
    roots = []
    for m, c in enumerate(curve):
        isolate(c, m, roots)
    assert len(roots) == 3 and abs(curve[0][0]+F(1, 2880)) < ERR
    for (a, b), lower in zip(roots, (59339650, 203493080, 298500910)):
        assert F(lower, 10**8) < a < b < F(lower+1, 10**8)
        print("Unique root in", float(a), float(b))
    first = -F(1, 46080)+F(55, 18432)/TAU**2+F(89201, 1382400)/TAU**4
    assert abs(curve[4][0]-first) < ERR
    assert abs(curve[8][0]-F(1, 72**2)/TAU**4) < ERR
    for n in (3, 4):
        knot = curve[4*n-1][-1]
        assert abs(knot-F(1, 4*(2*n*(n*n-1))**4)/TAU**4) < ERR
    print("K(1), K(2)", float(curve[4][0]), float(curve[8][0]))
    assert min(curve[3]+curve[4])-ERR > F('0.000056')
    assert F('0.000056')/4-tail(F(3, 4)) > F('0.000005')
    assert (curve[8][0]-ERR)/4-tail(F(3, 100)) > F('0.000000016')
    # A smaller smooth envelope with changes confined to 1% at either end.
    assert 2*F(22, 7)**2/(720*10**6) < F('0.000000028')
    assert F('0.000000028')/4 < F('0.000000016')
    for a, b in [(0, 8), (7, 9), (4, 12), (0, 16), (8, 12)]:
        means = [average(curve, a, b, p) for p in (0, 6)]
        assert min(map(abs, means)) > 64*ERR
        if a == 0 and b == 8:
            # The duration average has an extra eighth moment of y.
            assert (means[0]+ERR)/4 + tail(F(1, 8)) < 0
            assert (means[1]-64*ERR)/4 - F(256, 9)*tail(F(1, 8)) > 0
        print("Interval", F(a, 4), F(b, 4), "means", *map(float, means))


if __name__ == "__main__":
    main()
