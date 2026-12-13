"""Uniform bounds for all constant parallel magnetic fields in levels.md."""
from fractions import Fraction as F
from math import exp, factorial, pi, sqrt, tanh

T = 906000
R = 29898
q, mu = F(".303"), F(".28612")
delta = F(".001")
f = 1 - 2 * delta
lo, hi = F("3.1415"), F("3.1416")
h = F(".000754")


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


def minus(x):
    """Rational lower bound on exp(-x)."""
    require(0 <= x < 2**22, "range")
    y = 1 - x / 2**22
    for _ in range(22):
        y = F((10**30 * y * y) // 1, 10**30)
    return y


def proof():
    require(R == F(".033") * T, "net impulse")
    lower = sum(F(1, factorial(n)) for n in range(6))
    require(F("2.71") < lower and lower + F(7, 6 * 720) < F("2.72"), "Euler")
    require(lower**7 > (1 - delta) / delta, "log")
    require(1 / (2 * lower) < F(".43")**2, "energy factor")
    angular = (1 / delta - 1 / (1 - delta)) / 2 + 7
    require(angular < h**2 * f * R**2, "endpoint cost")
    lam = hi * T / R
    a = lo * T / (2 * f * R)
    require(2 * f > 1, "ordering")
    require(a * mu**2 > 1, "spatial tangent convexity")
    # Even the number bound has zero support beyond transverse momentum .3.
    z = mu**2 + F(".3")**2
    upper_exp = 1 / sum((a * z)**n / factorial(n) for n in range(40))
    require(upper_exp**2 < h**2 * z, "support")
    leading = f**2 * minus(lam * (1 / f - 1) * mu**2)
    correction = 4 * f**2 * h * (mu + 1 / (2 * mu * a))
    correction /= minus(lam * (1 - 1 / (2 * f)) * mu**2)
    require(leading > F(".98056") and correction < F(".04738"), "two terms")
    number = leading - correction
    energy = leading / F("2.72") - F(".43") * correction
    require(number > F(".93") and energy > F(".34"), "uniform in b")
    reference = q**2 * R * minus(lam * mu**2) / (2 * hi**2 * lam)
    require(F(".34") * R * reference > F("6.12"), "energy at zero field")
    print("Certified ratios above", float(number), float(energy), "(rounded)")


def table():
    m = float(mu)
    lam = pi * T / R
    a = lam / (2 * float(f))

    def kernels(u):
        z = m * m + u
        raw = exp(-a * z)
        err = float(h) * sqrt(z)
        return max(0., raw - err)**2, max(0., exp(-.5) * raw - err / sqrt(2))**2

    def evaluate(b):
        # Diagnostic only. At zero field integrate by fine midpoint quadrature.
        n, energy = 0., 0.
        if b:
            for j in range(int(.09 / (2 * b)) + 1):
                x, y = kernels(2 * b * j)
                weight = b if j == 0 else 2 * b
                n += weight * x
                energy += weight * y
        else:
            step = .09 / 32768
            for i in range(32768):
                x, y = kernels((i + .5) * step)
                n += step * x
                energy += step * y
        scale = float(q**2) * R / (2 * pi**2)
        ref = scale * exp(-lam * m**2) * (b / tanh(b * lam) if b else 1 / lam)
        count = scale * float(f) * n
        density = scale * float(f) * R * energy
        require(count > .93 * ref and density > .34 * R * ref, "diagnostic")
        return ref, count, density

    print("b, reference C, lower C, lower D, C/ref, D/(R ref) (rounded)")
    _, c0, d0 = evaluate(0.)
    for b in [0., .0001, .001, .0033, .01, .033, .1]:
        ref, c, d = evaluate(b)
        require(c >= c0 and d >= d0, "comparison with integral")
        print("%.5g %.8g %.8g %.8g %.8g %.8g" % (b, ref, c, d, c / ref, d / (R * ref)))


if __name__ == "__main__":
    proof()
    table()
