"""Rational bounds for the autonomous shared-mode clock in clock.md.

Run python3 -I -B clock.py. No external dependencies.
"""
from fractions import Fraction as F
from math import comb, isqrt


def sqrt_up(x, scale=10**30):
    """Upper endpoint of width <= 1/scale for a nonnegative rational."""
    return F(1 + isqrt(x.numerator * scale**2 // x.denominator), scale)


def bounds(K):
    # 98 < U < 99, 3.14159 < pi < 3.14160
    pilo, pihi = F("3.14159"), F("3.14160")
    N = 1000
    assert N < 32**2  # conversion angle times sqrt(N) is below pi/2
    Lmin = 4 * 98
    T = (2*N+4) * 99
    a = pihi / 98
    c = [F(1)] + [(pihi/Lmin)**j * sqrt_up(F(16*2**(2*j)+4**(2*j), 35))
                  for j in range(1, 5)]
    # Bounds for psi through its piecewise fourth derivative.
    g = [a, a*a, 2*a**3, 4*a**4]
    b = [F(1)]
    for i in range(4):
        b.append(sum(comb(i, j) * g[j] * b[i-j] for j in range(i+1)))
    assert b == [1, a, 2*a*a, 6*a**3, 22*a**4]
    C = [sum(comb(i, j) * c[j] * b[i-j] for j in range(i+1))
         for i in range(5)]
    J = 6 * a**3 * sqrt_up(F(128, 35*Lmin))
    assert C[3] < F(".000303") and C[4] < F(".000037")
    assert J < F(".0000191")
    K = F(K)
    assert K > 0
    r = F(54, 256)*C[4]/K**3 + sqrt_up(2/(105*pilo*K**5))*J
    d = F(2*5**5, 6**6)*C[3]**2/K**5
    eps = T*r
    delta = T*d + eps**2
    free = 2*c[4]/K**4
    return {
        "translated_norm": eps,
        "free_norm": eps+free,
        "internal_trace_distance": delta,
        "count_mean": N*delta,
        "count_variance": N*N*delta,
        "left_behind": eps**2,
        "kinetic_mean_shift": a*eps**2,
        "kinetic_variance_shift": 2*c[1]*a*eps+(a*eps)**2,
        "kinetic_initial_premium": c[1]**2/(2*K),
    }


def main():
    # Table entries in clock.md. All comparisons use exact fractions.
    checks = {
        8: ("4.7e-3", "2.2e-5"),
        16: ("6.7e-4", "4.5e-7"),
        32: ("9.9e-5", "1e-8"),
        100: ("4.5e-6", "2.1e-11"),
        500: ("6.6e-8", "4.4e-15"),
    }
    print("K", *bounds(32))
    for K, (clock, internal) in checks.items():
        values = bounds(K)
        print(K, *(f"{float(v):.9g}" for v in values.values()))
        assert values["free_norm"] < F(clock)
        assert values["internal_trace_distance"] < F(internal)
        assert values["count_mean"] < 1000*F(internal)
        assert values["count_variance"] < 10**6*F(internal)
        if K == 32:
            assert values["left_behind"] < F("1e-8")
            assert values["kinetic_initial_premium"] < F("2.3e-6")
            assert values["kinetic_mean_shift"] < F("3.2e-10")
            assert values["kinetic_variance_shift"] < F("7.7e-8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()
