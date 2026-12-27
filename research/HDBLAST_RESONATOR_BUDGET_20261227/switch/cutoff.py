"""A conditional high-pass alternative. Exact rational arithmetic."""
from fractions import Fraction as Q

from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit('Enable assertions')
base = Path(__file__).resolve().parents[1]
p = runpy.run_path(str(base.parent/'HDBLAST_POSITIVE_TRACKING_20261227'
                       /'pressure'/'pressure.py'))
tau, width, duration = Q('.00016'), Q('1e-5'), Q('2.1e-6')
bank = Q('.264')*duration
supply = Q('.4745')-Q(1,4)/24
entropy = Q('2.86')-Q(1,4)
# Replace the tail integrals on [0,.2] by the costs on [0,1].
assert Q('680000')/(Q('.68')*10**6) == 1
assert Q('22560000')/(Q('1.41')*10**6) == 16
# The lower bound for each E is still sufficient in the quadratic estimate.
assert (24*supply)**2 + (Q('25.2') - 24*supply)**2 < 322
assert sum(Q(24,n**5) for n in range(1,10)) > Q('24.88')
emin = Q('.75')*Q('.064')-Q('1.4')*width-2*bank/3-Q('3.1e-10')
assert emin > Q('.68')**2*Q('.10278215')
demand = Q('.441')*(1+(Q('1.4')*width+2*bank/3+Q('3.1e-10'))/emin)**3
assert demand < Q('.442') and Q('.442')/supply < Q('.953')
a = Q('1.36')
sin_lower = a-a**3/6+a**5/120-a**7/5040
assert sin_lower**2 > Q('.953') and 0 < a < Q('1.57')
assert a/(Q('.98')*duration) < 680000
assert Q('1.252')*Q('1.01')*Q('25.2')/Q('24.88')*Q('.205') < Q('.264')
r = Q('.352')
assert r*r*644*Q('1.252')**2 < Q('11.2')**2
excess = entropy*Q('11.2')/(322*Q('1.252'))*(Q(1,2)+r/6+r*r/12)
assert excess > Q('.041')
print('Hot transmission below',float(Q('.442')/supply),'entropy excess above',float(excess))

# Initial launch through age .15. Substitute the earlier bound at the minimum.
(sl,sh),_,(kl,_), (jl,_), (fl,fh) = p['state']('.10')
assert Q('.18') < sl < sh < p['s1'] < Q('.203')
for s in (Q('.18'),Q('.203')):
    assert s*(p['g0']-8*s) > Q('.18')
margin = Q('2e-7')
assert Q('.99')*Q('.18')*(p['admit']-tau)/2 > margin
assert Q('.18')*(Q('.01')*kl-tau/2) - p['reserve'] > margin
# H increasing from full power through age .52.
d = p['angle_integral'](fl,fh)[0]
assert Q('.13')*(kl*d-p['reserve']/jl-tau/2) > margin
assert Q('3e-6') > margin  # steering result in the pressure study
# Smoothing and optional line perturbation.
eps = Q('.56')*width
remaining = (1-eps)*(p['reserve']+margin)-eps*tau*Q('.205')/2-p['reserve']-bank/3
print('Separate bank inventory',float(bank),'minimum reserve surplus',float(remaining))
assert remaining > Q('1.5e-8')
assert remaining - Q('3e-10')-Q('1.57e-14')/3 > Q('1.47e-8')
