"""Rational margins for the relative-energy and current bootstrap in relative.md."""
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import json

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

T, R, K = 550000, 10**6, 25*10**9
m, M, L = F('.28'), F('.28612'), 452540941
P, V, k = F('3.61'), F('1.9e-11'), F('.00466')
assert P**2 > 13 and F('.303')**2/(2*F('3.141')**2) < k
assert F('.28611')*F('.9999') > m
assert M*F('.03')/L < V
archive = Path(__file__).resolve().parent.parent/'HDBLAST_PAIR_SOURCE_20261213'/'previous'/'inputs.zip'
with ZipFile(archive) as ar:
    raw = ar.read('base/input.json')
assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
for case in json.loads(raw)['inputs'].values():
    j = [F(row[1]) for row in case['incident']]
    assert max(map(abs,j)) < 5 and sum(abs(x-y) for x,y in zip(j,j[1:])) < 18

# Total variation of the slowly varying part of m''.
u, H = F('.168'), F('.03')
alpha = F('.9999')
assert F('452540942')/5201350000*((F('1.98')+F('.102'))/alpha + F('1.87')*(1/alpha-1)) < F('.19')
assert 151+154*10**6*20000*F('.0095')/L < 217
assert 5+151*u < 31
var_pr = 2*31*(18+217*u+151*F('.19'))
var_U = 30*u*F('.002')+u*F('.19')
assert var_U < F('.05')
var_P = 1+5*var_U+var_U*3*u**2+F('1.014')*6*u*F('.19')+180+var_pr
assert var_P < 5500
assert 1+2*F('.014')*F('2.014')+F('1.014')*3*u**2+25+31**2 < 1000
assert 6*F('3e-13')+F('1.014')*(4*F('3e-13')+F('3e-10'))+F('2e-17') < F('1e-8')
h, hv, error = F('1.5e-15'), F('8e-15'), F('1.5e-26')
assert M/L**2*1000 < h and M/L**2*(5500+1000*(1-alpha**3)) < hv
assert M/L**2*F('1e-8') < error
assert M/L**2*(1/F('4.69')**2 + F('1e-8')) < F('1e-19')

# All spinor constants multiply w^(-2), unless an extra power is indicated.
j0 = F('8e-15')
assert M*F('.000046')/L/4 < j0 and j0/m**2 < F('1e-12')
r0 = 4*j0**2/m**2 + h/(4*m)
dr0 = 100*j0**2/m**3 + 2*h/m**2
sr = T*error/2 + (T*2*V**2+hv/4)/m + T*2*h*V/m**2
dsr = T*2*error/m + (T*12*V**2+2*hv)/m**2 + T*18*h*V/m**3
res = r0+sr
ds = dr0+dsr+2*T*res+2*V/m+2*h/m**2
assert res < F('1.1e-14') and ds < F('1.3e-8')
assert V/2+h/(4*m)+res < F('1e-11')
# Boundary of translated ball. Only the leading m' term has been dropped.
edge = 4*j0**2/(3*R)**2+(2*h+hv)/(4*3*R)+T*error/2+2*T*V**2/(3*R)+2*T*h*V/(3*R)**2
assert 2*k*edge*(F(4,3))**2 < F('1e-20')

# Integrals on the larger centered ball, all directional factors in the HS norm.
assert 2*(K+1)/m+1 < F('2.718')**26
assert k*26 < F('.35')**2
assert k/(3*m**2) < F('.141')**2
assert k*(F(2,3)*26 + F(1,9)) < F('.286')**2
dsw, sw = F('4.6e-9'), F('1.5e-12')
assert ds*F('.35') < dsw and F('1e-11')*F('.141') < sw
# Initial graph accuracy relative to the first correction.
assert 4*(F('6e-26')*F('.141')+(F('1e-19')+3*V**2/m)*F('5e-8'))/8 < F('1e-25')
assert k/(2*R**2) < F('5e-8')**2

# Prefix energy. Gronwall in integral form, with sup norm on every prefix.
b, Wmax = F('.96'), F('1.001e-7')
assert F('.979')**2 < b and F('1.415')**2 > 2
a = T*F('1.415')/F('.979')*(dsw+sw)+T**2*F('1e-20')/b
assert (F('1e-4')+F('1.0000001')/F('.979'))/(1-a) < F('1.05')
y, d = F('1.08'), F('.744')
assert F('1.05')/F('.979') < y and F('1.05')**2/2 < d**2
assert y*Wmax < F('1.1e-7') and P*T*y*Wmax < F('.22')

# Primitive on a bootstrap prefix. W_* = W + 10^-21.
i2 = (20000+1/(2*F('4.4e-6')))*F('1e-7')+T*F('2e-21')
assert i2 < F('.0134')
endpoint = F('.286')*(d+F('1e-4'))
diag = P*d**2*i2/(2*m)+2*P*d*sw*T
transport = F('.141')*d*(P*y*i2+V*T)
derivative = F('.286')*dsw*y*T
background = F('1e-20')*y*T**2
total = endpoint+diag+transport+derivative+background
print('Upper cost coefficients, rounded',*[round(float(x),9) for x in (endpoint,diag,transport,derivative,background,total)])
assert total < F('.28')
# Last 20 time units at threshold. Use the integrated force direction there.
assert 851*F('3.85e-18') < F('1e-7')
x = F('3.17e-18') + F('5.65e-9')*y*((20000+1/F('4.4e-6'))*F('1e-7')+T*F('1e-21'))
assert x < F('1.52e-10')
assert F('1e-7')/F('1.45')-20*F('1.87')*x-F('.3000001')*F('1e-7')-F('1.01e-19') > F('3.25e-8')
print('Verified mass variation, reference state, relative energy, integrated current and last 20 units.')
