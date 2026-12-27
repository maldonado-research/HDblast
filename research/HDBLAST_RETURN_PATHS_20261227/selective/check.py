"""Stationary split return. Python 3 standard library, assertions enabled.

Uses published pressure and harmonic enclosures. Pass an optional path to
HDBLAST_POSITIVE_TRACKING_20261227/pressure/pressure.py for a fresh enclosure.
"""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise SystemExit("Enable assertions")

pi_hi, tau, eta = Q(22, 7), Q(".00016"), Q(".995")
delay_hi = pi_hi / 80000
# Rounded out from pressure.py state(.05001) and angle_integral.
sigma_lo, j_lo, j_hi = Q(".19267"), Q(".1958183"), Q(".195819")
sigma_hi = Q('.193')
k_lo, k_hi = Q(".2197015"), Q(".219702")
d_lo, d_hi = Q(".000485626"), Q(".000485627")
if len(sys.argv) > 1:
    fn = runpy.run_path(str(Path(sys.argv[1])))
    (sl, sh), _, (kl, kh), (jl, jh), (fl, fh) = fn["state"](".05001")
    dl, dh = fn["angle_integral"](fl, fh)
    assert sigma_lo < sl < sh < sigma_hi and fl > Q('.00005') and j_lo < jl < jh < j_hi
    assert k_lo < kl < kh < k_hi and d_lo < dl < dh < d_hi

ceiling_lo = 3*(k_lo*d_lo-Q(".000005")/j_lo)
ceiling_hi = 3*(k_hi*d_hi-Q(".000005")/j_hi)
assert Q(".00024347") < ceiling_lo < ceiling_hi < Q(".0002435")
u_lo = sigma_lo-j_hi*(k_hi*d_hi+2*Q(".0002435")/3)
assert u_lo > Q(".192")
assert (u_lo/sigma_lo)**5 > Q(".9993")**2
assert Q("1.35")**2 < u_lo/Q(".10278215") < sigma_hi/Q(".10278215") < Q("1.41")**2
assert Q(".056")*1410000 < 80000 < Q(".06")*1350000
assert 136000 < Q(".2")*1350000 and 16*1410000 <= 22560000
# F4 total variation <=10, integral absolute second derivative <=9.
def exp_lo(x, n):
    return sum(Q(x)**j/factorial(j) for j in range(n+1))


assert exp_lo("3.92", 9) > 50 and Q("3.92")**3*Q(".08") < 5
assert exp_lo(2, 5) > 7
assert 2*(Q(16,7)+Q(432,343))*Q("1.25") < 9
assert exp_lo(16, 48) > 8800000
assert Q(".2")**4/4+Q(16**4+4*16**3+12*16**2+24*16+24, 8799999) < Q(".011")
for q, h, target in [(Q("1e-8"), Q(".0002"), Q(".98")),
                     (Q("2.5e-6"), Q(".000031"), eta)]:
    assert (Q("1.8")*1350000*h)**3*q > 1
    err = (9*Q(".06")**2/16+Q(".011")+2*h*(Q("25.125")/Q(".112")+10)
           +10*h+h**2*(3+2*h))
    assert Q(".9993")*(1-2*err/24) > target

# Use monotone interval bounds on v in [0, 1/2]. All roots by integer cubes.
def root(x):
    """Enclose a real cube root on [0,1]."""
    n, m = 0, 10**16
    a, b = x.numerator*m**3, x.denominator
    hi = m+1
    while hi > n+1:
        j = (n+hi)//2
        if j**3*b <= a:
            n = j
        else:
            hi = j
    assert n**3*b <= a < (n+1)**3*b
    return Q(n,m), Q(n+1,m)


def gp(v):
    a, b = root(v)
    c, d = root(1-v)
    return 1+(1/b**2+1/d**2)/24, 1+(1/a**2+1/c**2)/24


def shape(v):
    a, b = root(v)
    c, d = root(1-v)
    return v+(a+1-d)/8, v+(b+1-c)/8


def flight(t, lo, hi):
    """Enclose integral of [1/t - 1.01 eta G']_+ across both halves."""
    a = Q("1.01")*eta
    lo, hi = Q(lo), Q(hi)
    assert 0 < lo < hi < Q(1,2)
    assert a*gp(lo)[0] > 1/t > a*gp(hi)[1]
    return ((1-2*hi)/t-a*(Q("1.25")-2*shape(lo)[0]),
            (1-2*lo)/t-a*(Q("1.25")-2*shape(hi)[1]))


# Frequency response of one row, with xi=2T delta.
tmax = Q(".8")
tmin = (tmax+Q(".032")/100)/Q("1.01")
assert 1/(Q("1.01")*gp(Q(".05"))[0]*tmin) < Q(".926")
perfect = flight(tmax, ".09559969748", ".09559969749")
spread = flight(tmin, ".08744684422", ".08744684423")
assert Q(".07011270") < perfect[0] < perfect[1] < Q(".07011271")
assert Q(".07991470") < spread[0] < spread[1] < Q(".07991472")
qratio = 1/(eta*Q("1.01")*gp(Q(1,2))[0])  # upper bound on Y/(eta C)
assert qratio < Q(".879")
assert (Q(".879")/tmin-1)/(1-tmax) < Q(".55")  # second encounter

# Coherent alternative. z is mixer return probability, alpha=5z before delay.
loss, z_max = Q(".975"), Q(".11")
assert (1-tmin/qratio)/loss < z_max
assert 5*(1-tmin) < Q("1.04") < Q("1.02")**2
assert Q(".12")+delay_hi*Q(".05")/tau < Q(".14")
assert Q("1.02")*Q(".14")**2/(1-z_max) < 1-loss
assert Q("1.02")*z_max < 1 and 5*z_max**2 < 1

for title, cost, upper in [
    ("resonant", perfect[1], ".00024276"),
    ("two encounters", spread[1], ".00024314"),
    ("coherent loop", Q("1.04")*spread[1]/loss, ".00024335"),
]:
    inventory = 3*tau/2+delay_hi*cost
    assert inventory < Q(upper) < ceiling_lo
    print(title, "flight/J <", float(cost), "total inventory/J <", upper)
print("pressure ceiling/J >", float(ceiling_lo))
