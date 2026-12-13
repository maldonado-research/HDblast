"""Rational margins for the compact electric pulse in short.md."""
from fractions import Fraction as F
from math import factorial


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    # Classical elementary enclosures.
    pi_lo, pi_hi = F("3.14159"), F("3.1416")
    rt_lo, rt_hi = F("1.732"), F("1.7321")
    assert rt_lo**2 < 3 < rt_hi**2
    a, T, q = F(".08"), 8, F(".303")
    m, M, R, b = map(F, (".286", ".287", ".36", ".7"))
    assert R**2 + M**2 < F(".461")**2
    assert 1 - (b*R)**2/(m**2 + R**2) > F(".835")**2
    assert 2*T*F(".461") - 2*pi_lo < F("1.1")
    assert F(3,32) - 1/(2*pi_hi**2) < F(".044")
    assert F(1,4) - F("1.1")*F(".044") > F(".2")
    area = a*T*F(3,8)
    assert area == F(".24")
    amp = F(".835")*F(".2")*a*T - area**2/2
    assert amp > 0 and amp**2 > F(".006")
    number = q**2/pi_hi**2 * (2*b*R**3/3) * F(".006")
    assert number > F("1.215e-6") and m*number > F("3.475e-7")
    assert F(".0408") < 3*rt_lo*pi_lo*a/(4*T)
    assert 3*rt_hi*pi_hi*a/(4*T) < F(".04082")
    exponent = F("6.295")
    assert 4*T*m**2/(3*rt_hi*a) > exponent
    exp_lo = sum(exponent**i/factorial(i) for i in range(25))
    local_prefactor = 5*q**2*a**2/(16*pi_lo*T)
    assert local_prefactor/exp_lo < F("1.349e-8")
    assert number > 90*local_prefactor/exp_lo
    assert number > 48000*local_prefactor/exp_lo**2
    print("Verified final particle count, energy and local rate comparisons for the compact pulse.")


if __name__ == "__main__":
    main()
