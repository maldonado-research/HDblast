"""Rational enclosures for the responsive-pressure construction."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Enable assertions")


def ex(x):
    assert 0 <= x < 1
    return sum(x**j/factorial(j) for j in range(12))+x**12/factorial(12)/(1-x/13)


e, end = F('1.8'), F('.1')
AL, AU = F('2.05912'), F('2.05913')
assert AL**2 < 1+e*e < AU**2
b0, b1 = F('1.33'), F('1.37')
assert b0**2 < 1+e**2-8/e**2 < F('1.331')**2
sl, sh = F('.192'), F('.20234')
g, G = 3*AL/e-e/AL, 3*AU/e-e/AU
si = (AL-F('1.331'))/(2*e)
# Refine initial upper bound with a separate lower square root.
assert F('1.33073')**2 < 1+e**2-8/e**2
sI = (AU-F('1.33073'))/(2*e)
assert sI < sh
# 1/sigma = 8/g + (1/si-8/g)*exp(g xi)
assert F(1, sl) > F(8,g)+(1/si-8/G)*ex(G/20)
assert AU-2*e*sl < b1
assert G-16*sl < 0
assert sh*(g-8*sh) > F('.189') and sl*(G-8*sl) < F('.20')
assert F('.218') < e/(6*b1) < e/(6*b0) < F('.226')
assert e**2*(1+e**2-b1**2) > F('7.6')
print("Ramp geometry and stress bounds passed")

# Bootstrap region.
Y0, p = F('.04'), F('.025')
Y = Y0+(2-e)*p
rad = p+3*Y/(2*e)
assert Y <= F('.045') and rad <= F('.063')
a = F('.76')
assert ex(4*(2-e)*rad**2)/b0 < a
m = F('8.08')
assert 8+16*(2-e)*(5*rad**2+8*Y**2/e**2) < m
assert 1+e**2-m/e**2 > F('1.7')
assert a*(5-F('7.6')/4) < F('2.5')
assert 2*e-16*Y**2/e > 0
assert a*(4+2*m/e**3) < F('5.2')
assert 3*F('5.2')/(2*e)+(F('.75')*F('2.5')+a*8)/e**2 < 7
assert 2-end*F('2.5')/2 > e
print("Regular untrapped wedge and potential bounds passed")

# Characteristic, velocity and work bounds.
assert ex(F('.26')) < F('1.30')
assert 7*end*F('1.30')/2 <= F('.455')
assert (2-e)*F('.455') < F('.1')
assert (5*F('3.142'))**2*F('.2') < F('7.1')**2
assert F('3.55')*end**2 < Y0
assert F('3.5')*F('3.55')*(1+F('.26')*F('1.3')/4)/3 < F('4.5')
assert F('4.5')*end**3 < p
assert b1*(F('4.5')*end+3*F('3.55')/(2*e)) < F('4.67')
assert (4+F('4.67')*end/2)**2 < 100*F('.189')
assert b0*3/(2*e) > F('1.10') and F('1.10')**2 > 3/e**2
upper = F('1.46')
assert b1*(F('4.5')*end/2+3/(2*e)) < upper
assert F('.226')*(F('.2')+4*Y0**2/e**2) < sl/2
cut = F('.099')
x = F('3.14')*5*(end-cut)
early = F('.218')*F('.189')*(x-x**3/6)**2
late = F('.218')*(8/e**2-upper**2)*(2*cut**2)**2/2
assert min(early, late) > F('9e-6') > F('5e-6')
print("Lower store bounds, early and late", float(early), float(late))

# Independent degree budgets including multiplicities.
D = 2538000
I4 = F("24.88")
approx = F("3.1415927")
avg = F(".189")/2
prefactor = 3*4500/(I4*D)
k = prefactor*approx**2/(6*D**2)
assert k < F("5.46e-17")
assert 9*F("5.46e-17")*19*10**13 < avg
limit = 173000
assert F("5.46e-17")*limit*(limit+1)*(2*limit+1)/6 < avg
single = prefactor*(approx**4/15+approx**2/(6*D**2))
assert single < F(".001389") and 68*F(".001389") < avg
print("Per-index ceilings, n=3 and uniform", float(9*k), float(single))
