"""Rational bounds for two disjoint sets of thermal frequencies. Python 3.12."""
from fractions import Fraction as F
from math import factorial


def exp_lower(x):
    return sum(F(x)**i/factorial(i) for i in range(61))


def check():
    e, ref = F("1.8"), F(".10278215")
    low, high = F(".68"), F("1.41")
    assert low**2 < F(".75")*F(".064")/ref
    assert high**2 > F(".203")/ref
    h = F(1,2000)
    assert (e*10**6*low*h)**3*F("1e-8")>1
    dmin,dmax = F(".08")/high,F(".08")/low
    assert dmin>2*h
    # F4 increases to x=2 at least, then use the unrestricted peak of x^4 exp(-x).
    assert exp_lower(2)>7
    assert F(256)*7/(6*exp_lower(4))<6
    i4_min = 24
    i4_max = 24*(1+F(1,32)+F(1,64))
    tails = F(".2")**4/4 + 2*sum(24*F(16**j,factorial(j)) for j in range(5))/exp_lower(16)
    variation=12
    alternating = 3*dmax
    ends = 2*h*(i4_max/(2*dmin)+variation)
    quadrature = variation*h+h*h*(3+2*h)
    total = alternating + tails + ends + quadrature
    supply = F(1,2)-total/i4_min
    assert supply>F(".473")>F(".4401")
    print('Guaranteed lower bound per class',float(supply))
    print('Capacity costs in unnormalised units',*(float(c) for c in (alternating,tails,ends,quadrature)))
    # Per-degree energy divided by h at y=(n-1)h and full entropy excess.
    single = h*(24+4*h*6+6*h*h*2+5*h**3)
    assert single < F(".0121")
    tau_max = F(".000324")
    demand = 24*(1-tau_max*F("2.56"))/(4*F("1.01"))
    excess = (1-1/exp_lower(16))/16*(1-single*F("1.25")/demand)
    assert demand>F("5.9") and excess>F(".062")>F(".04")
    print('Integrated entropy excess per class at half launch and above',float(excess))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use assertions.')
    check()
