"""Pressure-law sensitivity of the all-degree device. See stress.md."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit('Enable assertions')

e, ref = F('1.8'), F('.10278215')
slo, shi = F('.109'), F('.1927')
fmin = F('.00005')
K, d, j = F('.220'), F('.0013'), F('1.7')
p_min, p_max = F('-.10'), F('.45')
hardware = F('.000005')
cap = F('.000142')
assert ((1-p_min)*cap+hardware)/2 < F('.00024347')/3
assert 1-j*(K*d+(1+p_max)*cap/2+hardware) > F('.9985')
max_stock = 2*K*d/(1-p_max)
assert max_stock <= F('.00104') < F('.00107')
assert 1-j*(K*d+(1+p_max)*max_stock/2+hardware) > F('.998')
print('Reverse ceiling',float(max_stock))

# Enclosures from budget.py and reverse.py. Tighten width at fixed stock.
l, m, a, M = F('1.16'), F('1.024'), F('.927'), 95000
assert l**2 < F('1.105')**3 and F('1.105')*F('.648')/m < F('.7023')
beta_max=1/(F('1.01')*l*F('.996')*m)
assert a**24 < 1-beta_max
assert F('2.059')**2 < 1+e**2
glo=3*F('2.059')/e-e/F('2.059')
base=(e*10**6)**3*ref*F('1.01')/800*l*(glo-8*shi)
assert base**2*F('.9985')**3 > M**6
print('Beta ceiling',float(beta_max))

def sine_lower(j):
    x = min(j,24-j)*F('3.1415926')/24
    return sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(8))

cold = 1020000
assert 3*F('3.1415927')<F('9.43')
assert l*fmin>F('.037')**3
assert F('.037')*sum(F('3.4')**n/factorial(n) for n in range(20))>1
cost = F('9.43')/cold
for k in range(0,24,2):
    coeff = (1-a**(k+1))/(1-a**24)/sine_lower(k+1)
    if k==0:
        integral=e**2*1410000/(2*M**2)
    elif k==2:
        integral=F('3.4')/cold
    else:
        integral=F(1,(k-2)*cold)
    cost += coeff*integral
bound=3*F('6.50')*cost/(m*F('24.88'))
print('Forward B/J below',float(bound))
assert bound < F(".000140") < cap
