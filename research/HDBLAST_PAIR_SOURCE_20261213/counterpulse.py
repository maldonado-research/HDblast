"""Bounds for two prescribed fields, in rational arithmetic. Run with Python 3.9+."""
from fractions import Fraction as Q
from math import comb, factorial, isqrt

MU = Q("0.28611890789888017")
PL, PU = Q("3.14159"), Q("3.1416")
SCALE = 10**24
TS = Q("2.36")
PEAK = Q(1, 4) / TS**2


def up(x):
    return Q(-(-x * SCALE // 1), SCALE)


def down(x):
    return Q(x * SCALE // 1, SCALE)


def sqrt_lo(x):
    return Q(isqrt(x * SCALE**2 // 1), SCALE)


def sqrt_hi(x):
    return sqrt_lo(x) + Q(1, SCALE)


def decay_lo(x):
    """Lower bound on exp(-x), via (1-x/h)^h."""
    assert x >= 0
    y = max(0, down(1 - x / 65536))
    for _ in range(16):
        y = down(y * y)
    return y


def decay_hi(x):
    """Upper bound via the degree-40 Taylor polynomial for exp(x)."""
    assert x >= 0
    y = Q(1)
    for i in range(40, 0, -1):
        y = 1 + y * x / i
    return up(1 / y)


def sech_bounds(T, K, bins=64):
    """Out count lower, local count upper, and out to local energy ratio lower."""
    a = Q(1, 2)
    lower, upper = Q(0), Q(0)
    for j in range(1, bins + 1):
        v0, v1 = Q(j - 1, bins), Q(j, bins)
        z = max(v0**2, min(v1**2, Q(1, 2)))
        G = a * sqrt_hi(z * (1 - z))
        upper += (v1**3 - v0**3) * decay_hi(PL * MU**2 * T**2 / G)
        m0, m1 = MU + Q(".35") * v0, MU + Q(".35") * v1
        y = decay_lo(PU * m1 * T)
        base = down(2 * y / (1 + y**2))
        for l in range(1, bins + 1):
            k = l * K / bins
            error = a * (PU * k + 4 * T * k**2) / MU
            amp = max(0, down(base - error))
            lower += 2 * PL * (K / bins) * (m1**2 - m0**2) * amp**2
    upper *= 2 * a**2 / (3 * T**3)
    energy_hi = sqrt_hi(MU**2 + (a / T)**2 + a / (2 * T**2 * PL))
    return lower, upper, lower * MU / (upper * energy_hi)


def jet_bound(n, a, R):
    """Upper bound for |b_n| at all r >= R. Each list bounds |f^(j)|/j!."""
    assert n >= 2 and n % 2 == 0 and 0 < a < R
    x = Q(1, R)
    gap = 1 - a * x

    def product(f, g):
        return [up(sum(f[i] * g[k - i] for i in range(k + 1)))
                for k in range(min(len(f), len(g)))]

    def derivative(f):
        return [(i + 1) * t for i, t in enumerate(f[1:])]

    def reciprocal(f):
        q = [up(1 / gap**2)]
        for k in range(1, len(f)):
            q.append(up(sum(f[i] * q[k-i] for i in range(1, k+1)) / gap**2))
        return q

    def root(f):
        q = [sqrt_hi(f[0])]
        for k in range(1, len(f)):
            interior = sum(q[i] * q[k-i] for i in range(1, k))
            q.append(up((f[k] + interior) / (2 * gap)))
        return q

    B = [a * Q(sum(comb(n, n//2 - k) * abs(k)**j for k in range(-n//2, n//2 + 1)),
               2**n * factorial(j)) for j in range(n + 1)]
    D = [up(2*x*u + x*x*v) for u, v in zip(B, product(B, B))]
    D[0] += 1
    b = [v / 2 for v in product(derivative(B), reciprocal(D))]
    for j in range(1, n):
        d = root(D)
        D = [up(u + x**(2*j + 2) * v) for u, v in zip(D, product(b, b))]
        term = [(u + v) / 2 for u, v in zip(product(d, derivative(b)),
                                             product(derivative(d), b))]
        b = product(term, reciprocal(D))
    assert len(b) == 1
    return b[0]


def train_local_lo(n, a, T, bins=200):
    """Lower bound for the dimensionless local integral per period."""
    def field_square(z):
        return (a * Q(n, 2))**2 * z**(n - 1) * (1 - z)

    lower = Q(0)
    for i in range(bins):
        lo, hi = Q(i, bins), Q(i + 1, bins)
        g2 = min(field_square(lo), field_square(hi))
        g = sqrt_lo(g2)
        if g > 0:
            z = max(lo, min(hi, Q(1, 2)))
            denom = sqrt_hi(z * (1 - z))
            lower += down(g2 / denom * decay_lo(PU * (MU * T)**2 / g))
    return 2 * lower / bins


def train_bounds():
    n, T, N, R = 12, 10, 10**12, 60
    a_lo, a_hi = Q(4), Q("4.2")
    a2 = 4 * T**4 * PEAK**2 / n * Q(n, n - 1)**(n - 1)
    assert a_lo**2 < a2 < a_hi**2
    c = jet_bound(n, a_hi, R)
    ell = train_local_lo(n, a_lo, T)
    assert 2 * PU * N * c < R**n
    count = 4 * PU * R**3 * (Q(1, 3) + Q(1, 2*n - 3))
    energy = 4 * PU * R**4 * (Q(1, 4) + Q(1, 2*n - 4))
    return c, ell, count / (N * ell), energy / (MU * T * N * ell)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python without -O so checks are active")
    short = sech_bounds(TS, Q(".04"))
    long = sech_bounds(Q(5), Q(".003"))
    train = train_bounds()
    for label, row in (("short", short), ("long", long), ("train", train)):
        print(label, *(f"{float(v):.9g}" for v in row))
    assert short[0] > Q("1.327e-4") and short[1] < Q("2.03e-5")
    assert short[0] > Q("6.53") * short[1] and short[2] > Q("4.98")
    assert long[0] > Q("4.67e-8") and long[1] < Q("2.49e-15")
    assert long[0] > Q("1.88e7") * long[1] and long[2] > Q("1.74e7")
    assert train[0] < 237000000 and train[1] > Q(".02968")
    assert train[2] < Q("3.49e-5") and train[3] < Q("5.76e-4")
    print("All rational inequalities passed.")
