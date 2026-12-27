"""Rational upper bound on the high-index contribution for every prefix."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise SystemExit("Enable assertions")

T = Q('4e-10')
a = Q('.074')
e = Q('1.8')
theta = 1410000
D = theta*e
Y = 72
pi = Q('3.14159265358979')
c = Q('.99965745')
assert c*c+(2*a/(pi*e))**2 < 1
assert (a-2*T)/D >= Y*T
assert 5 < Y
assert 800*Q('1.41')**5 < 4500
I = Q('24.88')
assert 24*sum(Q(1, k**5) for k in range(1, 16)) > I


def partial(x, n):
    return sum(Q(x**k, factorial(k)) for k in range(n+1))


assert partial(4, 30) + Q(4**31, factorial(31))/(1-Q(4, 32)) < 55
poly = sum(factorial(4)//factorial(j)*(Y+1)**j for j in range(5))
tail = (3*4500*theta/I)*poly/(partial(Y, 170)-1)
assert tail < Q('1.236e-15')
upper = 1-c+55*tail/(12*T)
d = Q('.000438')
assert upper < Q('.000357') and d-upper > Q('.000081')
needed = 12*T*(d-1+c)/55
assert needed > 6*tail
print("At T*, weighted supply above the split at most", float(tail))
print("Required if exact", float(needed), "ratio above", float(needed/tail))
print("All prefixes up to T*, maximum deficit", float(upper),
      "minimum relative impulse excess", float(d-upper))
