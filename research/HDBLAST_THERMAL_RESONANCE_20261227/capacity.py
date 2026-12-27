"""Thermal covariance and simultaneous envelope count. Python 3.12."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit("Enable assertions")
parent = Path(__file__).resolve().parent.parent
old = runpy.run_path(str(parent/'HDBLAST_POSITIVE_TRACKING_20261227'/'pressure'/'pressure.py'))
state = old['state']
(smax_lo, smax), _, _, (jl, _), (fl, _) = state('.05')
(smin, _), _, _, (_, jh), (_, fh) = state('.05801')
assert smin > F('.191') and 16*smin > old['g1']
assert 16*smax-old['g0'] < F('.70')
assert old['s1'] < F('1.41')**2*old['reference']
assert jl > F('.1958') and 10**8 * old['offset'] == 1
assert jh/jl < F('1.006')
I4 = 24*sum(F(1, i**5) for i in range(1, 10))
I3, I2, I1 = F('6.5'), 3, 2
assert I4 > F('24.88')
assert 6*(sum(F(1, i**4) for i in range(1,10))+F(1,3*9**3)) < I3
w = 70000
assert F('1.8')**3*10**18*F('1.25')*fl > w**3
pad = (6*I3/w+F(12*I2,w**2)+F(8*I1,w**3))/I4
cone = F('1.01')*(F('1.25')+old['offset']/fl)*(1+pad)/(1-F('.7e-5'))
qmax = old['offset']+F('1.25')*fh
upper = I3+F(4*I2,w)+F(4*I1,w**2)+F(8,3*w**3)
eta_calc = 800*F('1.41')**4*qmax/jl * (6*F(22,7)/(10**6*I4)) * upper
C, eta = F('1.2628'), F('5.237e-6')
print('X/J cone ceiling and covariance factor', float(cone), float(eta_calc))
assert cone < F('1.262734') < C and eta_calc < eta

# For 0 < p <= .4, using the maximum value of p,
# check k=b sqrt(1-p^2/5)+.3p, b=2/sqrt(5).
p = F('.4')
assert F('.8')*(1-p*p/5)==(1-F('.3')*p)**2
assert (F('.3')*(1-F('.3')*p)) > F('.8')*p/5
tau, D = F('.00016'), F('.008')
delta = (F('.8')*C-1)/4
G = (F('.8')*C-1)/F('3.2')
assert delta == F('.00256') and G == F('.0032')
z = D/(4*tau)
assert z == F('12.5')
assert sum(z**k/factorial(k) for k in range(25)) > 100000
c = F('.920001')
assert 1-(1-F('1e-5'))/z < c
loss = F('1.006')*G*(D/(2*tau))**2/12
count = (F('.75')-delta-loss)*D/(F('.8')*eta*c)
print('Normalized variance cost below', float(loss))
print('Uniform joint envelope cap must exceed', float(count))
assert 1203 < count < 1204

# Independent steady benchmark with the shorter (instantaneous) cone.
q0 = old['offset']+F('1.25')*state('.05001')[4][1]
eta0 = F('5.11e-6')
assert eta_calc*q0/qmax < eta0
needed, coeff = -C, []
for t, b in ((tau, F('.1579')), (2*tau, F('.199172'))):
    level = F('.032')+F('.768')/(1+b*b)
    upper_atan = sum((-1)**j*b**(2*j+1)/(2*j+1) for j in range(5))
    area = (F('.032')-level)*b+F('.768')*upper_atan
    needed += 1/(2*level)
    coeff.append(eta0*area/(2*F('3.14159')*t*level))
assert min(coeff) > 0
print('Static envelope cap must exceed', float(needed/max(coeff)))
assert needed/max(coeff) > 2035

# Repeat the cone check for the longer, sine-weighted test.
length = F('.04')
(slo,_), _, _, (_,ji), (_,fi) = state('.09001')
assert slo > old['reference'] and 16*slo-old['g1'] > F('.39')
assert ji/jl < F('1.03')
eta_long = F('5.780e-6')
assert eta_calc*(old['offset']+F('1.25')*fi)/qmax < eta_long
low_pi, high_pi = F('3.14159'), F('3.1416')
gbar = (F('.0128')-3*tau*F('.39')+8*tau*delta*F('1.03')/length)/F('4.8')
assert gbar < F('.002646')
cost = F('.002646')+F('2.5')*(high_pi*tau/length)**2
assert F('1.5874')**3 < 4
required = (low_pi*tau)**2*(F('.5')+F('1.5874')*(F('.5')-delta))**3
squared = required/(3*(F('.8')*eta_long)**2*cost)
print('Sine window, cap exceeds', float(squared)**.5)
assert squared > F('1666.85')**2
