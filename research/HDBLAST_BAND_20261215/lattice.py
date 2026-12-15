"""Exact hopping error bounds for the lattice in lattice.md.

Run python3 -I -B lattice.py to check the worst-case deductions.
Use bounds(omega, delta, t_max) with integers or Fractions in bounds.py.
All means use 4M as energy denominator. Contrast errors divide by p**2.
Single-setting absolute errors apply at p=1.
The two filling checks use isolated signed work intervals for window II
at Omega=8. Their inputs are normalized by four per cell, even for one donor.
"""
from fractions import Fraction as F


def bounds(omega, delta, t_max, j_max=F(1, 2000), degree=6):
    """Return additive errors maximized over the indicated time and hopping."""
    args = (omega, delta, t_max, j_max)
    if any(not isinstance(x, (int, F)) for x in args):
        raise TypeError("Use exact rational inputs")
    om, det, t, j = map(F, args)
    if degree not in (2, 4, 6) or type(degree) is not int:
        raise ValueError("Expected cubic lattice degree 2, 4 or 6")
    if om <= 2 or min(det, t, j) < 0 or degree*j >= 1:
        raise ValueError("Outside the parameter domain")
    z = j*t
    q = 4*degree*z
    if q >= 1:
        raise ValueError("The commutator sum requires 4 D |J| T < 1")
    r = om + 2 + 1/om
    h = q*q/(2*degree*(1-q*q))
    g = j*q*(1+q*q)/(1-q*q)**3
    c = degree*z*z
    f = degree*j*j*t/2

    errors = {}
    for key, o, b, a in (("contrast", h, g, r*h/2),
                         ("absolute", 2*c, f, r*c/2)):
        errors.update({key+"_o": o, key+"_b": b,
                       key+"_e": o+b, key+"_l": (1+det/2)*o,
                       key+"_a": a, key+"_w": a+b+det*o/2})
    return errors


def sharp_work(omega, delta, t_max, j_max=F(1, 2000), degree=6):
    """Refine the scattering contrast in work only, leaving slopes unchanged."""
    e = bounds(omega, delta, t_max, j_max, degree)
    r = omega + 2 + F(1)/omega
    q = 4*degree*j_max*t_max
    return e["contrast_w"] - r*q*q/(16*degree)


def _filling_error(p, e):
    """Error of the work mean divided by p, window II at Omega=8."""
    return (2-p)*e["absolute_a"] + e["absolute_o"]/16 + e["contrast_b"]/4


def _baseline(p, single, double):
    return 2*(1-p)*single + p*double


def _window_errors(*args):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    if any(not isinstance(x, (int, F)) for x in args):
        raise TypeError("Use exact rational inputs")
    return bounds(8, F(1, 8), F(49, 5))


def check_crossing(single_lo, single_hi, double_lo, double_hi):
    """Check the unique positive-filling work zero for each setting."""
    e = _window_errors(single_lo, single_hi, double_lo, double_hi)
    assert 0 < single_lo <= single_hi and double_lo <= double_hi < 0
    # The derivative error is at most (R+delta) H + 2 G.
    assert 2*e["contrast_w"] < F(122, 10000)
    assert double_hi - 2*single_lo + 2*e["contrast_w"] < 0
    p, r = F(1, 10), F(17, 20)
    assert _baseline(p, single_lo, double_lo) - _filling_error(p, e) > 0
    assert _baseline(r, single_hi, double_hi) + _filling_error(r, e) < 0


def check_split(single_lo, single_hi, a_on_hi, b_on_lo):
    """Check opposite work signs with scattering for 0.26 <= p <= 0.29."""
    e = _window_errors(single_lo, single_hi, a_on_hi, b_on_lo)
    assert 0 < single_lo <= single_hi
    # Both bounds are affine, so the endpoints suffice.
    for p in (F(13, 50), F(29, 100)):
        err = _filling_error(p, e)
        assert _baseline(p, single_hi, a_on_hi) + err < 0
        assert _baseline(p, single_lo, b_on_lo) - err > 0


def check():
    """Check endpoints and sign margins with no floating point decisions."""
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = ((0, F(49, 5)), (F(1, 8), F(49, 5)), (F(3, 2), F(59, 5)))
    largest = bounds(8, F(3, 2), F(59, 5))
    for om in (3, 8):
        for delta, t in cases:
            for d in (2, 4, 6):
                assert not any(bounds(om, delta, t, 0, d).values())
                err = bounds(om, delta, t, degree=d)
                assert all(0 <= val <= largest[k] for k, val in err.items())
                assert err["contrast_e"] < F(18, 10000)
                assert err["absolute_w"] < F(14, 10000)
                # Conditional implications. The isolated margins need a
                # separate computation of the pulse on one cell.
                assert F(63, 1000) - err["contrast_e"] > F(61, 1000)
                assert F(56, 10000) - err["absolute_w"] > F(4, 1000)
    print("D <= 6, |J| <= 1/2000, T <= 11.8, delta <= 3/2, Omega = 3 or 8")
    print("Contrast error in E below 0.0018 p^2")
    print("Per-setting work error at p=1 below 0.0014")
    check_crossing(F(".004"), F(".005"), F("-.039"), F("-.0056"))
    check_split(F(".004"), F(".005"), F("-.035"), F("-.014"))
    for d in (2, 4, 6):
        assert sharp_work(8, F(1, 8), F(49, 5), degree=d) < F(".0046")
    print("Conditional work crossing and opposite sign checks passed")


if __name__ == "__main__":
    check()
