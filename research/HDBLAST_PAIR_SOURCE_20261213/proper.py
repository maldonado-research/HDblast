"""Invariant-source bound on sliding time windows. Standard library only.

The shell enclosure and the hypotheses on the current are specified in proper.md.
All comparisons use rational inequalities. Decimal output is for inspection only.
"""

from fractions import Fraction as F
from math import factorial

T = 906000
S = 1 / (F("4.699") * 452540941)
X = F("3.17e-18")
P0 = 10  # Upper bound on the norm of conditional mean signed birth momentum.
Q0 = F("5.01e-36")
SCALE = 10**18


def require(ok, reason):
    if not ok:
        raise ArithmeticError(reason)


def down(x):
    return F((x * SCALE) // 1, SCALE)


def exp_lower(x):
    # Lower bound for exp(-x), including the zero endpoint.
    require(0 <= x < 2**24, "exponential domain")
    u = down(1 - x / 2**24)
    for _ in range(24):
        u = down(u * u)
    return u


def mean_upper(x):
    # Upper bound for (exp(x)-1)/x via ten terms and the geometric tail.
    require(0 < x < 1, "accessible ball")
    return sum(x**i / factorial(i + 1) for i in range(10)) + x**10 / factorial(11) / (1 - x / 12)


def check(n, a, rho, cut, h, fraction, loss, limit):
    a, rho, cut, h, xi, loss, limit = map(F, (a, rho, cut, h, fraction, loss, limit))
    require(0 < xi <= 1 and 0 <= loss < 1 and n >= 2, "parameters")
    require(a > 0 and rho > 0 and 0 < cut <= 1, "radius")
    require((h == 0 and cut == 1) or 0 < h <= cut < 1, "window")
    z = S * T * (n + 1)
    max_r = rho * T

    def work(r):
        return Q0 + F("1.98") * (2 * X * r + F("5.65e-9") * n * r**2 / 12)

    def compare(left, duration, lead):
        # left is a lower bound for T_hit/T. duration bounds the window length/T.
        r = max_r * exp_lower(a * (1 - left))
        require(r > 0, "radius lower bound")
        m = duration * mean_upper(z * duration)
        end = 1 + z * m
        initial = exp_lower(a * duration)
        historical = (end - initial) / (a + z)
        transport = T * (S * (n + 2) * (m + historical) + X * m / r)
        magnetic = T * (X * duration / r + S * n * (1 - initial) / a)
        f = down((1 - loss) * (lead - transport - magnetic - P0 / r))
        require(0 < f <= 1, "retained impulse")
        time = T * duration
        decay = exp_lower(F(".258") * time / (f * r))
        cost = xi * F(".00147") * f**3 * r * decay / (F("2.72") * time)
        cost -= 2 * F("1e-23") * time / r
        ratio = cost * r**2 / work(r)
        require(ratio > F("1.10"), ("first hit", n, left, duration))
        return ratio, f

    checks = [compare(cut * i / 100, cut * (i + 1) / 100, F(1)) for i in range(100)]
    if h:
        # exp(a*h) is at least its positive Taylor polynomial.
        lead = 1 - 1 / sum((a * h)**i / factorial(i) for i in range(12))
        checks.append(compare(cut, h, lead))
    minimum = min(v[0] for v in checks)
    retained = min(v[1] for v in checks)
    cap = F("2.001e-25") * work(max_r) / F(".9999")**4
    require(cap < limit < F("2e-13"), "density")
    if n == 4096 and not loss:
        require(minimum > F("1.30") and retained > F(".119"), "example")
        require(cap < F("1.31e-11") * F(".118")**2 / 2, "kinetic ratio")
    print(f"{n:4d} {float(xi):8g} {float(loss):4g} {len(checks):4d} "
          f"{float(retained):.7f} {float(minimum):.7f} {float(cap):.7g}")


# N, growth, radius/T at deadline, transition, late width, rate, loss, density cap
CASES = [
    (12, "1", ".037", 1, 0, 1, 0, "2.6e-24"),
    (16, "1", ".038", 1, 0, 1, 0, "3.6e-24"),
    (512, "2", ".15", 1, 0, 1, 0, "1.8e-21"),
    (1024, "3.1", ".52", ".58", ".206", 1, 0, "4.3e-20"),
    (1450, "3.9", "1.4", ".46", ".16", 1, 0, "4.4e-19"),
    (2048, "5", "5.2", ".355", ".122", 1, 0, "8.5e-18"),
    (3000, "6.5", "40", ".265", ".087", 1, 0, "7.4e-16"),
    (4096, "8.4", "380", ".202", ".064", 1, 0, "9.1e-14"),
    (12, "1", "10000", 1, 0, "3e-9", 0, "1.84e-13"),
    (512, "2.7", "6", 1, 0, ".001", 0, "2.9e-18"),
    (512, "2.7", "600", 1, 0, "1e-5", 0, "2.9e-14"),
    (1450, "4.8", "250", ".455", ".214", ".001", 0, "1.4e-14"),
    (1450, "3.9", "1.7", ".46", ".16", 1, ".1", "6.5e-19"),
    (1450, "3.9", "6", ".46", ".16", 1, ".5", "8e-18"),
    (1450, "3.9", "450", ".46", ".16", 1, ".9", "4.5e-14"),
    (3000, "6.5", "230", ".265", ".087", 1, ".5", "2.5e-14"),
    (4096, "8.4", "460", ".202", ".064", 1, ".1", "1.33e-13"),
]


if __name__ == "__main__":
    print("   N   xi     loss rows min length cost/budget  r upper (rounded)")
    for row in CASES:
        check(*row)
