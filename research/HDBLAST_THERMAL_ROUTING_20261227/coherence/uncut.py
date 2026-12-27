"""Launch control for a grey input followed by a high-pass on every degree."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Run with assertions enabled")

# Frozen launch bounds from the earlier pressure calculation, age .10001.
sigma, ref = F(".19267"), F(".10278215")
j_lo, j_hi = F(".1958183"), F(".195819")
k_hi, d_hi = F(".219702"), F(".000485627")
ceiling = F(".0002435")
assert 3*(k_hi*d_hi-F(".000005")/j_hi) < ceiling
assert (F("1.01")*j_hi/800)**2*(ref/sigma)**5 < F(".000052")**2
assert (F("1.01")*j_lo/800)**2*(ref/F(".193"))**5 > F(".00005")**2
u_min = sigma-j_hi*(k_hi*d_hi+2*ceiling/3)
assert F("1.35")**2 < u_min/ref < F(".193")/ref < F("1.41")**2
e, r = F("1.8"), F(".042")
cold, hot = 1350000, 1410000
assert F("1.40")*F(".000052") < r**3
assert F("1.06")*F(".00005")*(e*cold)**3 > 90000**3
# Normalization and observed port. Integral bound in ../budget.py.
m0 = F("1.028")
assert F("1.00021")*F("1.0262")+6*F("1e-8")/(F("1.06")*F(".00005")) < m0

def integral_bounds(k):
    low = factorial(k)*sum(F(1, n**(k+1)) for n in range(1, 41))
    return low, low+F(factorial(k), k*40**k)

i4 = F("24.89")
assert integral_bounds(4)[1] < i4
hi = F(".25")
h = hi/90000
assert integral_bounds(3)[0]-2*h*integral_bounds(2)[1] > F("6.49")
phi = F("7.1")
assert 24/(F(22, 7)*(1+hi**2)) > phi
ratio = 3*phi*F("6.49")*(r**-2-hi**-2)/(2*i4*hot*m0)
assert ratio > F(".001")
print("All degrees, selector inventory / J above", float(ratio))

def sumsquares(n):
    return n*(n+1)*(2*n+1)//6

def g_floor(x):
    v = x/8
    assert 0 < v < 2
    # exp(v) below degree eight plus twice the next term.
    ev = sum(v**i/factorial(i) for i in range(9))+2*v**9/factorial(9)
    return (10**12*x//(ev**8-1))/F(10**12)

# z=u/r, 1 <= z <= 5. Keep only a finite set of the extra degrees.
n0, n1 = 1300000, 4000000
assert 5*r < hi
assert (5*r)**24 < F("1e-16")
blocks = 50
assert (n1-n0) % blocks == 0
step, dz = (n1-n0)//blocks, F(4, blocks)
partial = 0
for n in range(n0+step, n1+1, step):
    copies = sumsquares(n)-sumsquares(n-step)
    for j in range(1, blocks+1):
        x = n*(1+j*dz)/(e*cold)
        partial += copies*dz*g_floor(x)
ratio = 3*phi*partial/(i4*hot*m0*(e*hot)**3*r**2)
assert ratio > F(".00025") > ceiling
print("Finite extra degrees alone, selector inventory / J above", float(ratio))
