"""Necessary storage in the reversed reciprocal device, all active n >= 2."""
from fractions import Fraction as F
from math import factorial
if not __debug__:
    raise SystemExit('Enable assertions')

# Use surface and moment enclosures proved in beam.md and budget.py.
e, ref = F('1.8'), F('.10278215')
sl, sh = F('.109'), F('.1927')
K, d, ceiling = F('.220'), F('.0013'), F('.00086')
assert F('2.059')**2 < 1+e**2
assert e/(6*(F('2.059')-2*e*sh)) < K
assert F('.367')**3*F('.00021')**2 < d**3
assert 3*K*d < ceiling

# Include every pressure-compatible B, with no assumption that B/J<=.00023.
ratio = F('.998')
assert F('2.56')-8*sl < F('1.7')
assert 1-(K*d+2*ceiling/3)*F('1.7') > ratio
assert ratio**5 > F('.995')**2
assert ratio*sl/ref > F('1.02')**2 and sh/ref<F('1.41')**2
r = F('.068')
assert r**3>F('1.40')*F('.00021')
assert (e*1020000)**3*F('1.06')*F('.00005')>68000**3
# Upper M bound of budget.setup() used only U <= Sigma.
assert 123000**3>(e*10**6)**3*ref*F("1.01")/800*F('1.40')*(F("2.56")-8*sl)

b, a = F('.92'), F('.89')
assert b*F('1.01')*F('1.06')*F('.995')*F('1.024')>1
assert a**24 < 1-b
assert (1+a*(1-F(1,4)**24))/b>2

def integral(k):
    low=factorial(k)*sum(F(1,j**(k+1)) for j in range(1,41))
    return low, low+F(factorial(k), k*40**k)

assert integral(3)[0]-2*F(1,4*68000)*integral(2)[1] > F('6.49')
assert integral(4)[1] < F('24.89')
bound=3*F('7.1')*F('6.49')*(1-16*r*r)*e/(F('24.89')*123000*r*F('1.028'))
assert bound > F('.00107') > ceiling
print('All epochs, reversed two-port requires B/J above',float(bound))
