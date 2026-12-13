"""Rational bounds for the integrated outgoing number and energy after two ramps."""

from fractions import Fraction as F

PI0 = F("3.14159265")
PI1 = F(355, 113)
SCALE = 10**55
DELTA = F("1e-9")
OVERLAP = F("5e-7")


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


def upper(x):
    """Upper bound on exp(x) using (1-x/n)^(-n) and rounded-up squarings."""
    need(abs(x) < 4000, x)
    n = 2**36
    u = -((-SCALE * n) // (n - x))
    for _ in range(36):
        u = (u * u + SCALE - 1) // SCALE
    return F(u, SCALE)


def moments(y, L):
    """Upper moments of (y+Exp(2*pi))/L."""
    z, a = y / L, 1 / (2 * PI0 * L)
    m1 = z + a
    m2 = z * z + 2 * a * m1
    return m1, m2, z**3 + 3 * a * m2


def uniform():
    cmax = PI1 * F(".287") ** 2 / F(".01")
    cmin = PI0 * F(".286") ** 2 / F(".1")
    need(F("2.56") < cmin < cmax < 26, "local exponent")
    need(F("1.415")**2 > 2, "sqrt 2")
    need(1 / upper(-17) > 2 * 10**7, "digamma increment")
    need(upper(-cmin + F(".021")) < F(".08"), "peak occupation")
    need(cmin / (cmin + 24) > F(".096"), "central band")
    need(4 * upper(-2 * PI0 * 480) < F("1e-12"), "connection factors")
    y_max = (26 + 24) / (2 * PI0)
    need(PI1 * y_max**2 / 10000 < F(".021"), "exponent shift")
    m1, m2, m3 = moments(y_max, F(10000))
    need(1 + 3 * m1 + 3 * m2 + m3 < F("1.003"), "tail polynomial")
    need(2 + 5 * m1 + 4 * m2 + m3 < F("2.01"), "phase polynomial")
    for j in (1, 2):
        tail = 2 * F("1.003") * upper(j * (F(26, 99) - 24 + F(".021"))) / F(".198")
        need(tail < F("6e-10"), "angular tail")
    need(F("6e-10") + F("1e-12") < DELTA, "retained weight")

    # High momenta. The derivative estimates cover either ramp or their difference.
    K = F(4_000_000)
    a = F("1.01")
    need(K - 1000 >= K / a and (1 + 1000 / K) / 10 < F(".101"), "energy")
    need(K * F(".101") > 1, "number")
    # These constants multiply r^(-2) and r^(-3) respectively.
    first = (F(".1") + F(".4")) * a**2 / 4 + (300 + 50) * a**3 / K
    second = (
        F(".0016") * a**3 / 8
        + F(21, 16) * F(".04") * a**4 / K
        + F(45, 16) * 40 * a**5 / K**2
        + 50 * a**3 * first / K**2
    )
    need(first < F(".13") and second < F(".0003"), "ultraviolet")
    ref = F(".1") * F(".198") / (2 * PI1 * upper(cmax / F(".99")))
    need(ref > F("1.4e-14"), "single reference")
    amplitude = 4 * 10**7 * upper(-80) * F("1.415") * K**2
    need(F("1.67e-7")**2 < 2 * ref, "reference square root")
    need(F("1.01")**2 > F("1.02"), "amplitude bound")
    rel = amplitude / F("1.67e-7")
    tail = 5 * F(".0003")**2 * F(".101") / K**2 / (2 * ref)
    need(2 * F("1.01") * rel + rel**2 + tail < OVERLAP, "pulse overlap")


def bracket(b0, b1, t0=1000, t1=10000):
    b0, b1 = F(b0), F(b1)
    need(F(".01") <= b0 <= b1 <= F(".1"), "beta")
    c0, c1 = PI0 * F(".286")**2 / b1, PI1 * F(".287")**2 / b0
    need(1000 <= t0 <= t1 <= 10000, "width")
    L0, L1 = b0 * t0**2, b1 * t1**2
    y = c1 / (2 * PI0)
    D = PI1 * y * y / L0
    y_min = (c0 / (2 * PI1)) / (1 + y / L0)
    C = PI0 * y_min**2 + 2 * (y_min + 1 / (2 * PI1))
    B = (c1 + 2) / (2 * PI0)
    H = F("2.01") * upper(c1 / 99 + D) / (F(".198") * 36)

    def ratio(t):
        y = (c1 + t) / (2 * PI0)
        m1, m2, m3 = moments(y, L0)
        return upper(PI1 * y * y / L0) * (1 + m1 + (1 + t / c0) * (2 * m1 + 3 * m2 + m3))

    bound = ratio(1)
    for j in range(1, 24):
        w = min(1, 2 * upper(c1 / 99 - j) / F(".198"))
        step = ratio(j + 1) - ratio(j)
        need(step >= 0, "bin monotonicity")
        bound += step * w
    U = bound + DELTA
    P = upper(-c0 + D) / 2
    p = (1 - DELTA) / (2 * F("1.415") * upper(c1))
    need(U + H / L0 < F("1.02"), "overlap premise")
    V = (1 - DELTA) * C - H - B
    lo = 1 - DELTA - P * U + min(V / (L0 + B), V / (L1 + B)) - OVERLAP
    hi = U - p + H / L0 + OVERLAP
    need(H / L0 < F(".000037"), "coherent correction")
    return lo, hi, H / L0


if __name__ == "__main__":
    uniform()
    print("min beta, max beta, lower, upper, phase bound (decimals for inspection)")
    for left, right, low, high in (
        (".01", ".1", ".9606", "1.0103"),
        (".01", ".02", "1.000001", "1.0103"),
        (".02", ".046", ".9981", "1.0018"),
        (".04", ".046", ".9981", ".9999"),
        (".044", ".046", ".9981", ".9994"),
        (".046", ".1", ".9606", ".9995"),
        (".01", ".01", "1.00004", "1.0089"),
        (".02", ".02", "1.000002", "1.0017"),
        (".045", ".045", ".9983", ".9993"),
        (".1", ".1", ".9617", ".9736"),
    ):
        lower, upper_bound, coherence = bracket(left, right)
        print(left, right, *(f"{float(v):.10g}" for v in (lower, upper_bound, coherence)))
        need(F(low) < lower < upper_bound < F(high), (left, right))

    print("min T, max T, lower, upper at beta in [.031,.032]")
    for t0, t1, low, high in (
        (1000, 1050, "1.000008", "1.00059"),
        (3000, 10000, ".99983", ".999991"),
    ):
        lower, upper_bound, _ = bracket(".031", ".032", t0, t1)
        print(t0, t1, *(f"{float(v):.10g}" for v in (lower, upper_bound)))
        need(F(low) < lower < upper_bound < F(high), (t0, t1))
