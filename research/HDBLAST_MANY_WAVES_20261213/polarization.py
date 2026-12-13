"""Rational margins for cumulative electrical work with logarithmic subtraction."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit('Keep assertions enabled.')

P = 15
K = 4*10**6
m = F('.28')
mu = F('.28612')
Ymax, V = F('1.1e-7'), F('1.9e-11')
kappa = F('.303')**2/(2*F('3.141')**2)
assert kappa < F('.005')
Bmin, Bmax = F('.049'), F('.084')
delta = F('1e-6')
# B(K,mu) - 2 Z = 2 kappa/3 * [log((1+sqrt(1+(mu/K)^2))/mu)-z+z^3/6].
# As in HDBLAST_AFTER_CONTACT_20261213/history.py, checked here explicitly.
def exponential(x):
    terms = [x**i/factorial(i) for i in range(24)]
    return sum(terms), sum(terms)+terms[-1]*x/(24-x)


assert exponential(F('1.9444'))[1] < 2/mu
small = (mu/K)**2
assert exponential(F('1.9446'))[0] > (2+small)/F('.28611')
assert F('.303')**2/(6*F('3.142')**2)*(F('1.9444')-F(5,6)) > F('.001722')
assert kappa/3*(F('1.9446')-F(5,6)+small) < F('.001724')
assert 2*(F('.023')+F('.001722')) > Bmin
assert 2*(F('.04')+F('.001724')) + delta < Bmax
# Radial and angular errors after translating by at most one.
assert kappa/F(9999) + 2*kappa/(K-1)*(1+V/Ymax) < delta
# Test derivatives and source norm.
eps = F('.000012')
assert 2*(P*Ymax+V)/m < eps
assert kappa/(12*m*m) < F('.005')
assert kappa/(3*m*m) < F('.141')**2
h, d = F(200), F('.5')
A0, A2 = 1-d/h, 1-4*d/(3*h)
s = F('.041')
assert A2 < (1+s*s)*A0**2
assert 2/d + 2*eps + h*eps**2 < F('4.00003')

# Integrated mass contribution on all prefixes through tau.
Dmax, root = F('5.6e-15'), F('7.49e-8')
assert root**2 > Dmax
m1, m2 = F('8.5e-12'), F('8.45e-12')
assert F('2.92e-14') + m2 < m1
k0 = F('.361')
assert k0**2 > F('.35')**2
mass = F('4.7e-19')
offset = F('1e-28') + k0*F('2.92e-14')*F('1e-14')
slope = k0*(m1+m2) + F('.146')*V*mu*F('6e-5')
assert offset + slope*root + F('1.9e-6')*Dmax < mass

# Oscillation of D0 y plus the moment M.
A = F('1.5e-11')
force = (F('1.87') + F('5.65e-9'))*F('7.91e-12')
diag = P*Dmax/(2*m)
movement = F('.141')*(P*Ymax+V)*root
assert force+diag+movement < A
assert F('3.464')**2 < 12
# Extra projection floor for the last 200 units via window.md.
x = h*F('.000148')
dec = sum((-x)**i/factorial(i) for i in range(6))
assert (1/F('1.45')-1+F('.6999999')*dec)*F('1e-7')-F('1.02e-19') > F('3.68e-8')

ratio = F('.073')
for field, floor in [('3.25e-8','1e-19'), ('3.68e-8','2.5e-19')]:
    E, limit = F(field), F(floor)
    # Contrary assumption bounds sigma/|mean y| by ratio.
    rhs = F('.96')*ratio-A*h/(F('3.464')*E)
    assert rhs > 0
    assert rhs**2 > Bmax*(F('.02')*(1+ratio**2)+(mass+limit)/E**2)
    factor = A0**2*(1-s*ratio-delta*Ymax/(Bmin*E))**2 / (
        (1+delta/Bmin)*A2 + F('.005')*F('4.00003')/(Bmin*h))
    assert 1-s*ratio-delta*Ymax/(Bmin*E) > 0
    assert factor > F('.990')
    margin = F('.990')*(F('.02')+F('.001722')/2)-F('.02')*(1+ratio**2)
    assert margin*E**2-mass > limit
    print('Logarithmic subtraction, projected field above', field,
          'mean cumulative electrical work above', floor)
