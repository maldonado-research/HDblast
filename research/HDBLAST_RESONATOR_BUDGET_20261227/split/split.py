"""Rational estimates for common intensity transmission in each thermal class."""
from fractions import Fraction as F
from math import factorial


def exp_lower(x):
    """Positive Taylor terms give a lower bound for exp(x), x > 0."""
    assert x > 0
    return sum(F(x)**i / factorial(i) for i in range(61))


def check():
    # Frozen carrier labels and harmonic grid from the earlier model.
    lo, hi = F(".68"), F("1.41")
    fixed_left, fixed_right = F(".136"), F("22.56")
    assert fixed_left / lo == F(".2") and fixed_right / hi == 16
    h = F(1, 2000)
    assert (F("1.8") * 10**6 * lo * h)**3 * F("1e-8") > 1
    dmin, dmax = F(".08") / hi, F(".08") / lo
    assert dmin > 2*h
    i4max = 24 * (1 + F(1, 32) + F(1, 64))

    # Endpoint and edge estimates from the frequency assignment.
    assert exp_lower(2) > 7 and 256*7 / (6*exp_lower(4)) < 6
    upper4 = sum(24 * F(16**j, factorial(j)) for j in range(5)) / exp_lower(16)
    tails4 = F(".2")**4/4 + 2*upper4
    costs = 3*dmax + tails4 + 2*h*(i4max/(2*dmin) + 12) + 12*h + h*h*(3+2*h)
    eta = F(".4745")
    emin = eta * 24
    assert F(1, 2) - costs/24 > eta
    assert F(".442") / eta < F(".932")
    etotal = i4max + 24*h + 4*h*(8+6*h) + 6*h**2*(3+2*h) + 5*h**3*(2+h)
    assert etotal < F("25.2")
    assert emin**2 + (F("25.2") - emin)**2 < 321
    print("Upper transmission bound", float(F(".442") / eta))

    # B multiplies the intensity expansion starting at t^2/2.
    v = F("2.7")
    assert 54/exp_lower(3) < v
    upper3 = sum(6 * F(16**j, factorial(j)) for j in range(4)) / exp_lower(16)
    tails3 = F(".2")**4/4 + upper3
    bmin = 3 - v*dmax/4 - tails3 - 2*h*(3/dmin + v) - v*h - h*(2+2*h)
    assert bmin > F("2.86")

    # Imported demand and support inequalities from the smoothed input.
    delta, tau, pi = F("1e-5"), F(".00016"), F(22, 7)
    assert F(".5") - 5*pi*delta > F(".49")
    assert 1 - 4*delta > F(".9999")
    demand, support = F("11.2"), F("1.252")
    assert 24*F(".49")*(1-2*tau*F("2.56"))*F(".9999") / F("1.01") > demand
    assert F("1.25") + 98*delta < support
    r = F(".353")
    assert r**2 * 642 * support**2 < demand**2
    scale = F("2.86") * demand / (321*support)
    excess = scale * (F(1, 2) + r/6 + r*r/12)
    assert scale/2 > F(".0398") and excess > F(".0453") > F(".037")
    print("Lower coefficient bound", float(bmin))
    print("Lower entropy excess by degree two and four", float(scale/2), float(excess))

    # Fixed carrier labels and mean-square amplitude slopes.
    umin = F(".75")*F(".064") - F("1.4")*delta
    assert lo**2 * F(".10278215") < umin
    assert F(".203") < hi**2 * F(".10278215")
    assert F(".441") * (1+F("1.4")*delta/umin)**3 < F(".442")
    rate = F(".205") + (F("1.801")+F(".205"))/2 + tau*4
    assert rate < F("1.21") and rate / (2*umin) < 13
    assert 13 * (1+fixed_right/lo) < 445
    print("Physical thermal power log-slope magnitude below 445 per model time")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
