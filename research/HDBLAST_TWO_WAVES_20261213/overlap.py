"""Reproduce the fixed-field comparisons in context.md. Python standard library."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F

PI = D("3.14159265358979323846264338327950288419716939937510582097494459")
MU = D(".28611890789888017")
Q = D(".303")
# R, separate sum, uniform field, equal projections, shared/separate ratio.
TABLE = [
    (".0100", "1.185E-23", "5.012E-19", "9.364E-16", "7.905E+7"),
    (".0319", "8.420E-12", "2.375E-10", "2.518E-9", "2.991E+2"),
    (".0500", "1.283E-9", "1.080E-8", "4.872E-8", "3.798E+1"),
    (".1000", "1.949E-7", "5.655E-7", "1.201E-6", "6.163E+0"),
]


def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def rates():
    # alpha = 1. Count pairs once, including both spin states.
    d = PI * MU**2
    c = Q**2 / (4 * PI**3)

    def source(y):
        return c * y**2 * (-d / abs(y)).exp() if y else D(0)

    def compare(h, k):
        return source(h) + source(k), (source(h + k) + source(h - k)) / 2

    require(compare(D(0), D(0)) == (0, 0), "zero")
    eps = D("1e-50")
    print("R       separate   uniform    shared     shared/separate")
    for row in TABLE:
        r = D(row[0])
        y = r / D(2).sqrt()
        low, high = compare(y, y)
        uniform = source(r)
        ratio = high / low
        require(abs(ratio / (d / (D(2).sqrt() * r)).exp() - 1) < eps, "ratio")
        vals = [f"{v:.3E}" for v in (low, uniform, high, ratio)]
        require(vals == list(row[1:]), vals)
        print(row[0], *vals)
        for i in range(33):
            h, k = r * (D(i) / 32).sqrt(), r * (D(32-i) / 32).sqrt()
            for sign in (-1, 1):
                separate, shared = compare(h, sign * k)
                require(low*(1-eps) <= separate <= uniform*(1+eps), (r, i, "sum"))
                require(uniform*(1-eps) <= shared <= high*(1+eps), (r, i, "shared"))


def work():
    # Unit R, j and alpha. Map patch conduction currents to harmonic currents.
    for zeta in [F(0), F(1, 3), F(1)]:
        y3, y12 = F(4, 5), F(3, 5)
        yp, ym = y3 + zeta*y12, y3 - zeta*y12
        for jp, jm, w3, w12 in [(1, 7, 16, -9), (1, -7, -12, 12), (-1, -7, -16, 9)]:
            modes = y3 * F(jp + jm, 2), y12 * zeta * F(jp - jm, 2)
            require(sum(modes) == (yp*jp + ym*jm) / 2, "projection")
            if zeta == 1:
                require(modes == (F(w3, 5), F(w12, 5)), "signed work")
                print(f"j+ = {jp}, j- = {jm}, work = {modes[0]} + ({modes[1]}) = {sum(modes)}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 60
        rates()
    work()
