"""Rational certificates for early resonator loading. Run with Python 3.12 -IB."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
import runpy

if not __debug__:
    raise SystemExit('Enable assertions')
base = Path(__file__).resolve().parent
old = runpy.run_path(str(base.parent / 'HDBLAST_POSITIVE_TRACKING_20261227'
                         / 'pressure' / 'pressure.py'))
state = old['state']
s0 = F('.10001')
tau = F('.00016')
dt = F('.004')
C = F('1.264')
P0 = F('.0002435')
P1 = F('.0002439')
R = F('5e-6')
half = F(1, 2)
delta = F('1e-5')

# Full launch, every sampled age s in [.10,.10401], effective age s-.05.
(sl, sh), _, (_, kmax), (jl, _), (fl, _) = state('.05')
(smin, _), _, _, (_, jmax), (_, fmax) = state('.05401')
assert jl > F('.1958') and 16*smin > old['g1'] and 16*sh-old['g0'] < F('.70')
assert smin > F('.191') and fl > F('.00005') and fmax < F('.000053')
assert old['s1'] < F('1.41')**2*old['reference']
assert kmax < F('.22')
for end, bound in [(s0, P0), (s0+F('.0005'), P1)]:
    _, _, _, (_, j), (low, high) = state(end-F('.05'))
    _, dmax = old['angle_integral'](low, high)
    # H/J = weighted D plus 8 Var(Sigma) / J in the smoothed case.
    ratio = 3*(kmax*(dmax+8*(old['Jmax']*delta)**2/jl)-R/j)
    print('Age through',float(end),'B/J below',float(ratio))
    assert ratio < bound

# Harmonic throughput in the whole instantaneous cone.
I4 = 24*sum(F(1,i**5) for i in range(1,10))
I3, I2, I1 = F('6.5'), 3, 2
assert I4 > F('24.88')
assert 6*(sum(F(1,i**4) for i in range(1,10))+F(1,3*9**3)) < I3
qmin = F('1.25')*fl
w = 70000
assert F('1.8')**3 * 10**18 * qmin > w**3
assert smin > old['reference']
padding = (6*I3/w + F(12*I2,w**2) + F(8*I1,w**3))/I4
# J(s)/smoothed J(s) <= 1/(1-.70 delta).
limit = F('1.01')*(F('1.25')+old['offset']/fl)*(1+padding)/(1-F('.70')*delta)
print('Hot supply X/J below',float(limit))
assert limit < C

# Weighted finite-interval bound, no division by an unknown small excess.
eps = F('1e-8')
assert sum((F('.84')*dt/F('.000163'))**i/factorial(i) for i in range(40)) > 1/eps
a = F('1.84')
extra = (1-C/a)*(1-eps)/(a-1)
assert extra > F('.3726')
assert P0/(F('1.5')+extra) < F('.0001301')
assert P0/F('1.5') < F('.000163')
print('Extra inventory per tau J above',float(extra))
print('Passive equal-split shorter lifetime below',float(P0/(F('1.5')+extra)))
assert P0/tau-1-extra < F('.15')
assert (tau*(F('1.5')+extra)-P0)/(3*kmax) > F('.000085')
print('Minimum added angular deficit at unchanged J',
      float((tau*(F('1.5')+extra)-P0)/(3*kmax)))
for t, a, bound in [('0.00014','2.3','.139'),('0.00015','3.2','.333'),
                    ('0.00016','7.6','.689')]:
    t,a = F(t),F(a)
    z = P0/t-F('1.5')
    peak = 1-C/a-(a-1)*z/(1-eps)
    print('Shorter lifetime',float(t),'required peak W/J above',float(peak))
    assert a >= F('1.84') and peak > F(bound)
# Integrate signed work, using the second ceiling throughout the short interval.
z = P1/tau-F('1.5')
floor = 1+z-(P0-F('1.5')*tau)/F('.0005')
assert 0 < z < C and floor > F('.666') and (floor-F('.666'))**2 > 4*C*z
print('Net work exceeds 66.6 percent of emitted energy on the short interval')

# Independent thermal covariance constraint on the number of stored amplitudes.
qmax = old['offset'] + F('1.25')*state('.05001')[4][1]
tmax = F('1.41')
thermal = (I3+F(4*I2,w)+F(4*I1,w**2)+F(8,3*w**3))
per_mode = 800*tmax**5*qmax/jl * (6*F(22,7)/(10**6*tmax*I4)) * thermal
print('Upper bound B/J per harmonic copy and species, averaged over hot ports',
      float(per_mode))
assert 36*per_mode < F('.0001')*(F('1.5')+extra)
assert 29*per_mode < F('.00015')
print('At tau = .00010 a uniform mode cap must be at least 37 with the loading test')

# A prompt field can interfere with the outward leakage. Use square completion
# in the two weighted branches. Test additive powers separately.
for r, mu, a, target in [(F('.0135'), F('11.83'), F('1.85'), F('1.52206')),
                         (F('.138'), None, F('1.94'), F('1.52356'))]:
    m = (mu/(2*(1+mu))+mu/(2+mu)-mu*r if mu is not None else F('1.5')-2*r)
    drive = 1-r-(C-r)/a
    assert a >= F('1.84') and drive > 0 and m > 0
    lower = m+drive*(1-eps)/(a-1)
    assert lower > target > P0/tau
    print('Prompt ratio cap',float(r),'would require B/(tau J) above',float(lower))
