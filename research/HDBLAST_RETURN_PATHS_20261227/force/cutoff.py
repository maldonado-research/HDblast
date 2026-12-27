"""Rational pressure exclusion for a long mandatory return flight."""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled")

delay = F(".000056")
delta = F(".00001")
span = F(".002")
z = F(".032")
unit = 10**15


def root(x):
    return F(isqrt(x * unit**2 // 1), unit)


def cube(n):
    v = 1 << ((n.bit_length()+2)//3)
    while v**3 > n:
        v = (2*v + n//(v*v))//3
    assert v**3 <= n < (v+1)**3
    return v


def exp_lo(x):
    assert 0 < x < 1
    return sum(x**i/factorial(i) for i in range(16))


def exp_hi(x):
    return exp_lo(x)+2*x**16/factorial(16)


# Bracket the unaveraged launch state at age 0.10.
e = F("1.8")
al = root(1+e*e)
ah = al+F(1, unit)
gl, gh = 3*al/e-e/al, 3*ah/e-e/ah
d = root(1+e*e-8/e**2)
il, ih = (al-d-F(1, unit))/(2*e), (ah-d)/(2*e)
assert 0 < gl/ih-8 and gh < F("2.56")
sl = gl/(8+(gh/il-8)*exp_hi(gh/20))
sh = gh/(8+(gl/ih-8)*exp_lo(gl/20))
jl = sl*(gl-8*sh)
jh = sh*(gh-8*sl)
ref = F(".10278215")
K0, J0, f0 = F(".219703"), F(".195818"), F(".00005138")
assert e/(6*(al-2*e*sh)) < K0 and jh < J0
assert F("1.01")*jh/(800*(sl/ref)**2*root(sl/ref)) < f0

# Monotonicity, growth bounds, and the decrease in K during the test.
duration = span+delta
assert gh**2/32 < F(".205")
smin = sl-F(".205")*duration
assert 0 < 16*smin-gh and 16*sh-gl < F(".53")
assert jl > F(".1958")
assert 2*e*jl/(ah-2*e*sl) > F(".50")
assert F(".50")/(1+F(".50")*span) > F(".49")
assert 0 < 3*gl/2-4*sh and 3*gh/2-4*smin < F("3.08")
qmax = F("1e-8")+F("1.25")*f0*exp_hi(F("3.08")*duration)
assert qmax**2 < F(".002")**3
# q D'/D=(1+1/sqrt(1-q^(2/3)))/3.
assert (1+1/root(F(".998")))*F("3.08")/3 < F("2.06")
assert (exp_hi(F("2.06")*duration)-1)/duration < F("2.07")

# Mean deficit at the slightly enlarged initial width f0.
# Integer grids round G, q and q^(2/3) upward, sqrt(1-q^(2/3)) downward.
n = 40000
assert unit % n == 0
v = [cube(i*unit**3//n) for i in range(n+1)]
total = 0
for i in range(1, n+1):
    G = i*unit//n + (unit+v[i]+1-v[n-i]+7)//8
    q = unit//10**8 + (f0.numerator*G+f0.denominator-1)//f0.denominator
    power = cube(q*q*unit)+1
    total += unit-isqrt(unit*(unit-power))
d0 = F(".00048564")
assert F(total, n*unit) < d0

# Weight normalized by actual power. The mean age offset from .10001 is span/2.
upper = 3*(K0*(d0*(1+F("2.07")*(span/2+delta)-F(".49")*span/2)
               +8*(F(".205")*delta)**2/F(".1958"))
           -F(".000005")/J0*(1-F(".53")*(span/2+delta)))
assert upper < F(".00024405")
print("Pressure ceiling on weighted store/power below", float(upper))


def cdf(t):
    return t**3*(10-15*t+6*t**2)


def lower_at(t):
    if t == 1:
        return F(0)
    line = span*(cdf(min(1, t+delay/span))-cdf(t))/(30*t*t*(1-t)**2)
    u = (1-F(".53")*delay)*line
    return sum((1-z)*T*u/(F(".8")*u+z*T) for T in (F(".00016"), F(".00032")))/2


# Both u and the resulting cost decrease, so evaluate at each right endpoint.
assert cdf(1) == 1 and cdf(0) == 0
cells = 4096
lower = F(0)
for i in range(1, cells+1):
    t = F(i, cells)
    mass = cdf(t)-cdf(F(i-1, cells))
    lower += mass*(lower_at(t)*unit//1)
lower /= unit
print("Weighted store/power required above", float(lower))
assert lower > F(".00024420")
print("Excluded mandatory flight lengths at or above", float(delay))
