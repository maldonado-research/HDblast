"""Two fixed thermal windows for a pressure-responsive kinetic source.

Run python3 -IB kinetic.py. The certificates use exact rational arithmetic.
The final diagnostic lines are separate floating estimates.
"""
from fractions import Fraction as Q
from math import exp, factorial, hypot, isqrt, sqrt

if not __debug__:
    raise SystemExit("Enable assertions.")


def root(q):
    grid = 10**16
    lo = isqrt(q.numerator*grid**2//q.denominator)
    return Q(lo, grid), Q(lo+1, grid)


def exponential(x):
    assert 0 < x <= 7
    lo = sum(x**k/factorial(k) for k in range(31))
    return lo, lo + x**31/factorial(31)/(1-x/32)


def deficit(q):
    # Integer bisection for y=q^(1/3), then enclose 1-sqrt(1-y^2).
    m = 10**10
    lo, hi = 0, m
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**3*q.denominator <= m**3*q.numerator:
            lo = mid
        else:
            hi = mid
    return 1-root(1-Q(lo,m)**2)[1], 1-root(1-Q(hi,m)**2)[0]


def primitive(x):
    # Before normalization, integral of the fixed angular smoothstep window.
    if x <= Q(1,25):
        r = 25*x
        return (r**3-r**4/2)/25
    if x <= Q(24,25):
        return x-Q(1,50)
    return Q(24,25)-primitive(1-x)


def band(left, cells=1000):
    lo = hi = last = Q(0)
    la = deficit(left)
    for k in range(1, cells+1):
        x = Q(k,cells)
        ra = deficit(left+x/1000)
        cdf = primitive(x)*25/24
        assert cdf >= last
        lo += la[0]*(cdf-last)
        hi += ra[1]*(cdf-last)
        la, last = ra, cdf
    assert last == 1
    return lo, hi


d1, D1 = band(Q("0.000064"))
d2, D2 = band(Q("0.001064"))
dmin = (82*d1+18*d2)/100
dmax = (D1+D2)/2
slope = Q("0.4")*(d2-D1)
assert Q("0.0039") < dmin < dmax < Q("0.0051")
assert Q("0.00136") < slope < Q("0.4")*(D2-d1) < Q("0.00138")
print("Band mean brackets", *(float(x) for x in (d1,D1,d2,D2)))

# Source bounds from monotonicity of Sigma in integrated age.
e = Q("1.8")
a,A = root(1+e*e)
b,B = root(1+e*e-8/e**2)
s,S = (a-B)/(2*e), (A-b)/(2*e)
g,G = 3*a/e-e/a, 3*A/e-e/A
assert g > 8*S
for x, lower in [(Q("0.05"),Q("0.192")), (Q("0.75"),Q("0.064"))]:
    assert g/(8+(G/s-8)*exponential(G*x)[1]) > lower
l, u = Q("0.064"), Q("0.20233")
assert S < u
bl, bu = Q("1.33"), Q("1.831")
assert a-2*e*u > bl and A-2*e*l < bu
jl, ju = Q("0.13"), Q("0.205")
assert min(l*(g-8*l),u*(g-8*u)) > jl and G**2/32 < ju
zmax = Q("0.166")
assert 16 > 2*e*G/bl+4*e**2*ju/bl**2
assert 16*u-g-2*e*u*(g-8*u)/(A-2*e*u) < zmax
assert G+2*e*ju/bl < Q("3.2")
assert zmax*dmax < slope and zmax < 30*(1-dmax)
hmax = e*ju/(6*bl)
assert 2*hmax*(Q("3.2")+5*Q(22,7)+Q(".00138")) < Q("1.76")
vmin = e*jl/(6*bu)*dmin
assert vmin > Q("0.000083")
umin = min(Q("0.192")-hmax, l-hmax*dmax)
assert umin > Q("0.10278215")*Q("0.78")**2
print("V above",float(vmin),"U above",float(umin))

# Static frequency plateau, using the coldest comparison spectrum.
temp = 780000
D = e*temp
qlo, qhi = Q("0.000064"), Q("0.002064")
assert Q("0.04")**3 == qlo and qhi < Q("0.128")**3
assert D*Q("0.04")*Q("0.9") > 50000
assert D*Q("0.128")*Q("7.1")+1 < 1300000
h = Q(1,50000)
assert 1/(D*Q("0.04")) < h
area = 65/exponential(Q(1))[1]-4553/exponential(Q(7))[0]
assert (1-h**2)*(area-5*24*h) > Q("19.75")
i4 = 24*(1+Q(1,32)+Q(1,64))  # tail after j=2 by integral test
available = 800*Q("0.78")**5*Q("19.75")/i4
needed = 1000*ju*Q(".82")*25/24
assert available > 181 and needed < 176 and needed < Q(".97")*available
print("Power per dq above",float(available),"required below",float(needed))
# Prior scalar impulse bound at T=1.9e-7 using pi>3.14.
assert (2*1300000*Q("0.00000019")/(e*Q("3.14")))**2 < dmin*(2-dmin)
print("All rational checks passed.")


def numerical_mean(left):
    def smooth(x):
        y = min(1,25*x,25*(1-x))
        return y*y*(3-2*y)
    n = 40000
    return sum((1-sqrt(1-(left+x/1000)**(2/3)))*smooth(x)
               for x in ((j+.5)/n for j in range(n)))/(.96*n)


m1,m2 = numerical_mean(.000064),numerical_mean(.001064)
assert d1 < m1 < D1 and d2 < m2 < D2
print("Numerical means", m1,m2)
A0 = hypot(1,1.8)
si = (A0-sqrt(A0*A0-8/1.8**2))/3.6
g0 = 3*A0/1.8-1.8/A0
sf = g0/(8+(g0/si-8)*exp(.75*g0))
for age,sigma,factor in [(0,si,1),(.8,sf,.82*m1+.18*m2)]:
    v = .3*sigma*(g0-8*sigma)*factor/(A0-3.6*sigma)
    print("Age",age,"Sigma",sigma,"V",v,"U",sigma-v)
