"""Exact rational checks for the variable-subtraction diagnostic in moving.md."""
from fractions import Fraction as F


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    # Each log derivative is a polynomial of degree at most five in x.
    # Equality at six distinct rational points establishes each identity.
    for j in range(6):
        x = F(j, 5)
        dx = -x * (1 - x**2)
        dL = -x
        assert dL + (-1 + x**2 / 2) * dx == -x**3 * (3 - x**2) / 2
        assert dL + (-1 - x**2) * dx == -x**5
    # Use the elementary bracket 3.14159 < pi < 3.14160.
    lo, hi = [F(".303")**2 / (6*p**2) for p in (F("3.14160"), F("3.14159"))]
    # -log(1-d) <= d/(1-d), and exp(-d) > 1-d.
    d = F("1e-4")
    assert hi * d / (1-d) < F("1.56e-7")
    # x >= 1 - (mu/K)^2. The electric factor is increasing on [0,1].
    gap = F("6e-15")
    assert (F(".28612") / (4*10**6))**2 < gap
    x = 1-gap
    floor = 1-F("2e-14")
    assert x**3 * (3 - x**2) / 2 > floor
    assert F("7.75e-8") < lo*d*floor/2
    assert hi*d/2 < F("7.76e-8")
    print("Verified moving coefficient derivatives, contraction bound and closed pulse margins.")


if __name__ == "__main__":
    main()
