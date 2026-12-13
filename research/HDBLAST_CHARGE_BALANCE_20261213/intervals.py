"""Check the time-dependent bounds in intervals.md using rational arithmetic."""

from fractions import Fraction as F
from math import factorial

T = 906000
sigma = 1 / (F("4.699") * 452540941)
X = F("3.17e-18")


def require(condition, why):
    if not condition:
        raise ArithmeticError(why)


def mean_upper(z):
    # (exp(z)-1)/z = sum z^i/(i+1)!. Bound the tail by a geometric series.
    require(0 < z < 1, "exp range")
    return sum(z**i / factorial(i + 1) for i in range(10)) + z**10 / factorial(11) / (1 - z / 12)


def moving(n, a, rho, limit):
    # Logarithmically increasing first-hit barrier. Each interval includes both ends.
    rho, limit = F(rho), F(limit)
    z = sigma * T * (n + 1)
    length = rho * T
    scale = 10**10

    def down(x):
        return F((x * scale) // 1, scale)

    first = F("5.01e-36")
    rate = F("5.65e-9") * n / 12
    minimum = None
    require(0 < a < 65536 and 0 < z < 1, "parameter range")
    for i in range(100):
        l, b = F(i, 100), F(i + 1, 100)
        # exp(-a(1-l)) >= (1-a(1-l)/65536)^65536.
        # Round down after each squaring.
        e = 1 - a * (1 - l) / 65536
        for _ in range(16):
            e = down(e * e)
        r = length * e
        require(r > 0, "barrier")
        mean = mean_upper(z * b)
        h = T * (sigma * (n + 2) * (b * mean + (1 + z * b * mean) / (a + z)) + X * b * mean / r)
        f = down(1 - h)
        require(f > 0, "effective length")
        v = F(".258") * T * b / (f * r)
        require(0 < v < 4096, "source")
        # Normalize the cost and work inequalities by the actual hit radius squared.
        attenuation = 1 - v / 4096
        for _ in range(12):
            attenuation = down(attenuation * attenuation)
        lo = F(".00147") * f**3 * r / (F("2.72") * T * b) * attenuation - F("1e-23") * T * b / r
        hi = first / r**2 + F("1.98") * (2 * X / r + rate)
        require(
            lo > F({900: "1.44", 1024: "1.86", 1280: "1.52", 1450: "1.52"}[n]) * hi,
            ("interval", n, i),
        )
        if minimum is None or lo / hi < minimum:
            minimum = lo / hi
    budget = first + F("1.98") * (2 * X * length + rate * length**2)
    cap = F("2.001e-25") * budget / F(".9999") ** 4
    print("Moving", n, "minimum cost/budget and density bound", float(minimum), float(cap))
    require(cap < limit < F("2e-13"), "moving density")
    if n == 1024:
        require(cap < F("1e-17") * F(".118") ** 2 / 2, "kinetic ratio")


if __name__ == "__main__":
    for row in [
        (900, 3, ".36", "1.8e-20"),
        (1024, 4, ".65", "6.7e-20"),
        (1280, 6, "3.2", "2.1e-18"),
        (1450, 10, "100", "2.3e-15"),
    ]:
        moving(*row)
