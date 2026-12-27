"""Lower bounds for the ramp and upper bounds for the scalar deficit."""
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise SystemExit("Enable assertions")

scale = 10**14


def root(x, up=0):
    return Q(isqrt(x.numerator*scale**2//x.denominator)+up, scale)


def cube(a):
    if not a:
        return 0
    k = 1 << ((a.bit_length()+2)//3)
    while True:
        nxt = (2*k+a//(k*k))//3
        if nxt >= k:
            assert k**3 <= a < (k+1)**3
            return k
        k = nxt


def quantile_bound():
    # Left endpoints. Round down all but the subtracted term.
    m = 100000
    s = scale
    roots = [cube(i*s**3//m) for i in range(m+1)]
    total = 0
    for i in range(m):
        g = max(0, i*s//m + (roots[i]+s-roots[m-i]-1)//8)
        total += cube(g*g*s)
    return Q(total, s*m)


e, ref = Q('1.8'), Q('.10278215')
a, b = (root(1+e*e, i) for i in (0, 1))
lo, hi = (root(1+e*e-8/e**2, i) for i in (0, 1))
s0, s1 = (a-hi)/(2*e), (b-lo)/(2*e)
g0, g1 = 3*a/e-e/a, 3*b/e-e/b
assert Q('.20232994') < s0 < s1 < Q('.20233')
assert g1**2/32 < 1 and (s0-Q('.001'))*(g0-8*s1) > Q('.18')
assert s1/ref < Q('1.41')**2
f0 = Q('1.01')*(g0-8*s1)*ref**2*root(ref/s1)/(800*s1)
assert f0 > Q('.00004412')
q = quantile_bound()
d = Q('.000438')
assert q > Q('.70236') and (2*d/q)**3 < f0**2
print("Lower sums for integral, initial f", float(q), float(f0))
pi = Q('3.14159265358979')  # lower bound
N = 1300000
duration = pi*root(d*(2-d))*e/(2*N)
assert duration > Q('6.4365e-8')
T = Q('5e-8')
c = root(1-(2*T*N/(pi*e))**2)
assert 1-c < Q('.00026429') and c-1+d > Q('.0001737')
assert 3*pi**2*d > Q('.01296')
print("Duration lower bound, maximum deficit, minimum excess at test T",
      float(duration), float(1-c), float(c-1+d))
# Early radial null dust comparison, w <= 16^2 t^2 and J0 <= g^2/32
Klo, Khi = e/(6*b), e/(6*(a-2*e*s1))
assert Klo > Q('.14') and Khi < Q('.226')
assert Klo*Q('.18')*(1-Q('.016')**2) > Q('.025')
assert Khi*g1**2/32 < (s0-Q('.001'))/2
assert Khi*g1**2/32 * (16*T)**2 * Q('.0005') < Q('1.5e-17')
# A loose upper bound on the angular deficit through 0.001.
sl = s0-Q('.001')
f1 = Q('1.01')*(g1-8*sl)*ref**2*root(ref/sl, 1)/(800*sl)
q1 = Q('1e-8')+Q('1.25')*f1
assert q1**2 < Q('.002')**3
# Jensen on q^(2/3), divide by 1+sqrt(1-q1^(2/3)).
assert (Q('1e-8')+Q('.625')*f1)**2 < (Q('.0005')*Q('1.998'))**3
print("Radial comparison through first 0.001 and work shift at T verified")
