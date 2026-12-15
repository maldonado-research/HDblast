"""Exact arithmetic for the Fourier yield bounds in threshold.md."""
from fractions import Fraction as F
from math import factorial, isqrt

U = F("98.064")
DELTA = F(".000100011")
E = F(".5")
Q_LO = F(".499899989")
PI_LO = F("3.14159")

# Mean excess cap in percent of E, trusted interval length b, interpolation
# order m, lower edge mu of the shifted polynomial Rayleigh quotient, claim.
TESTS = [
    ("0", ".02", 16, ".00010598", "4e-43"),
    ("0", ".5", 84, ".00010122", "4e-114"),
    ("0", "1.75", 158, ".00010070", "1e-131"),
    (".01", ".02", 13, ".00015816", "2e-32"),
    (".02", ".02", 11, ".00021771", "5e-26"),
    (".05", ".02", 8, ".0003970", "8e-17"),
    (".1", ".02", 6, ".0006753", "6e-11"),
    (".2", ".02", 4, ".0013886", "4e-6"),
    (".3", ".02", 3, ".0022540", ".0004"),
    (".4", ".02", 3, ".0022540", ".008"),
    (".5", ".02", 2, ".0042264", ".025"),
    (".5", ".046", 4, ".0031938", ".0071"),
    (".7", ".042", 3, ".0047334", ".099"),
    ("1", ".035", 2, ".0073963", ".67"),
]


def base_check():
    assert E**2 - F(".01")**2 > Q_LO**2 and E-Q_LO == DELTA
    x = F(".0005")
    upper = sum(x**j/factorial(j) for j in range(6)) + x**6/factorial(6)/(1-x/7)
    assert 2*(upper-1)/(20*F("5.1e-7")) < U
    # Machin identity with alternating series bounds
    def angle(q, n):
        return sum(F((-1)**j, q**(2*j+1)*(2*j+1)) for j in range(n))
    assert PI_LO < 16*angle(5, 8)-4*angle(239, 3)


def legendre(b, m, mu):
    # P_j(p/q) multiplied by j! q^j is an integer.
    assert 0 < mu < b
    x = 1 - 2*mu/b
    p, q = x.numerator, x.denominator
    prev, val = 1, p
    assert val > 0
    for j in range(2, m+1):
        prev, val = val, (2*j-1)*p*val - (j-1)**2*q*q*prev
        assert val > 0, (j, m, mu, b)
    return F(val, factorial(m)*q**m)


def root(x, up=False):
    scale = 10**16
    return F(isqrt(int(scale**2*x)) + int(up), scale)


def bound(b, m, mu, D, average=None, length=U):
    assert D < mu and m > 0
    legendre(b, m, mu)
    if average is None:
        average = 1 + b/(2*(E+Q_LO))
    gap = root(mu)-root(D, True)
    assert gap > 0
    ratio = (root(b, True)+root(mu, True))/gap
    residual = length*b*average/(PI_LO*(2*m+1)) * ((length*b/8)**m/factorial(m))**2
    return ratio**2 * residual


def fixed_sign():
    # Integrate (d-D) times (1-k^2/6 - 1203 d^2)^2 from D to b.
    assert U**2/8 < 1203
    for k, b, D, premium in [(1, ".02", ".0069", ".0135"),
                             ("1.5", ".02", ".0052", ".01"),
                             (2, ".015", ".0024", ".0045")]:
        b, D = F(b), F(D)
        assert F(".000100212") < D-F(premium)*E
        c = 1-F(k)**2/6
        assert c-1203*b*b > 0

        def integral(j):
            return (b**(j+2)-D**(j+2))/(j+2)-D*(b**(j+1)-D**(j+1))/(j+1)
        margin = c**2*integral(0)-2406*c*integral(2)+1203**2*integral(4)-D**2/2
        assert margin > F("1e-7")
        print("Fixed sign, action, band, mean floor, integral margin", k, float(b), float(D), float(margin))


def main():
    base_check()
    fixed_sign()
    print("Premium (%), band, order, mu, computed upper, rounded upper")
    for premium, width, m, floor, cap in TESTS:
        D = DELTA + E*F(premium)/100
        value = bound(F(width), m, F(floor), D)
        print(premium, width, m, floor, f"{float(value):.8g}", cap)
        assert value < F(cap)
    # Opposite angular channel, w(d)=d/delta, uses its own mean weight.
    assert E**2 - F(".01")**2 < F(".499900")**2
    other = bound(F(".02"), 16, F(".00010598"), DELTA, F(100))
    print("Other helicity, zero premium, b=.02", float(other))
    assert other < F("4e-41")
    # E(U)^2-E(0)^2 = .01^2 * expm1(.002), and exp(x) <= 1/(1-x).
    moving = F(".000100212")
    x = F(".002")
    assert E**2 + F(".01")**2*x/(1-x) < (Q_LO+moving)**2
    drift = bound(F(".02"), 16, F(".00010598"), moving)
    print("Moving parent, no vertex work, b=.02", float(drift))
    assert drift < F("4e-43")
    b, mu = F(".02"), F(".0013886")
    factor = (root(b, True)+root(mu, True))/(root(mu)-root(DELTA, True))
    assert factor < F("6.555")
    damaged = (root(bound(b, 4, mu, DELTA), True) + factor*F(".001"))**2
    print("Residual norm ratio .001, zero premium, b=.02", float(damaged))
    assert damaged < F(".0000465")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
