"""Exact visibility and thermal delay bounds. Standard library, Python 3.12."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Enable assertions")

# Branchwise 2 by 2 positive semidefinite minor.
gamma, mu, r = F('.465'), F('4.46'), F('.04008')
p, q = F('.945057'), F('1.754122')
for w, value in ((1,p),(2,q)):
    assert 0 < value < w < mu
    assert (w-value)*(mu-value) > (gamma*value)**2
m = (p+q)/2-mu*r
a = F('1.867')
rate = 1-r-(F('1.264')-r)/a
assert a >= F('1.84') and rate > 0 and m > 0
lower = m+rate*(1-F('1e-8'))/(a-1)
assert lower > F('1.52188') > F('.0002435')/F('.00016')
print('Inventory ratio required at low coherence',float(lower))

# Earlier harmonic capacity and uniform grid constants.
h = F('.0005')
cap = (F('.4745')-F('.25')/24)*F('24.88')
assert cap > F('11.5')
assert 12+4*h*h < 13
assert F('25.125')+3*h*h < F('25.126')
# z is the phase step, not the carrier frequency.
lo, hi = F('.00008'), F('.00032')
z = F('.083')
assert (hi/F('1.8'))**3 < F('1e-8')*z**3
assert (2-F('.268'))**2 < 3
assert 1/(1-z*z/24) < F('1.001')
error = z*F('.268')
for start,goal in [(lo,F('.43')), (F('.00016'),F('.225'))]:
    lim = error+F('1.001')*(F(39,680000)+F('25.126')/80000)/(start*cap)
    print('Correlation magnitude below',float(lim),'from delay',float(start))
    assert lim < goal < gamma
