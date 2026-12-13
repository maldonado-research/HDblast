"""Check signed shell margins against the adjacent wave study and input data."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from zipfile import ZipFile
import json
import sys

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
# This also checks the input digest, incident integrals and mass-work estimate.
waves = run_path(str(root / 'HDBLAST_FINITE_CHANNEL_20261213' / 'waves.py'))
for test in ('variation', 'single', 'pair'):
    waves[test]()

alpha, eps, mu, rate, K = [waves[key] for key in ('a', 'eps', 'mu', 'lam', 'K')]
assert alpha == F('.94') and K == 25*10**9
H, U = F('.03'), F('.2')
E, gap = F('.02'), F('1e-17')
a0lo, a0hi = F('4.699'), F('4.7')
with ZipFile(root / 'HDBLAST_PAIR_SOURCE_20261213' / 'previous' / 'inputs.zip') as archive:
    records = json.loads(archive.read('base/input.json'))['inputs']
for record in records.values():
    assert a0lo < F(record['first_state'][0]) < a0hi
    assert F(record['incident'][-1][0])/alpha < F('.007')

# Through s = 4.2 there are at most two returns. Include a possible proper
# force error for either of the two perfect-end oscillator prescriptions.
s, delay = F('4.2'), F(2)
assert 2*delay < s < 3*delay and s < 9
mem = 2*U*((s-delay)+(s-2*delay))/alpha**2 + s*F('1e-6')
assert mem < F('1.09') and mem+F('15.5') < F('18.8')

# Q includes the fixed electric subtraction. The mass subtraction appears
# separately in both the density and the trace.
Q = 305*10**9
xi = 3*eps*F('.04')*mu**2/(4*rate**2)
d, shift = F('2.2e-48'), F('7e-42')
assert xi*H**2 < d and 2*xi*(1300+2*H**2) < shift
r, trace, W = F('8e-14'), F('9.32e-11'), F('9.35e-11')
rplus = eps*Q/alpha**4
M2 = (eps*F('.028')*K/alpha**3)**2*Q
assert d < rplus < r
assert M2 < (trace-shift)**2
assert 4*rplus+shift < W and M2 < (W-4*rplus-shift)**2
assert (r+trace)/3 < F('3.11e-11')
assert W < F('1.01e-10')
print('Signed errors below 8e-14 in e, 3.11e-11 in p and 9.35e-11 in 3(e+p).')

# Jumps in incident amplitude are over before the measurement window.
amin = a0lo*alpha
Bmax = 1+E+H
assert amin > F('4.4') and 1-d > F('.99999') and 1-d-H > F('.9699')
assert Bmax == F('1.05') and 1/(a0hi*Bmax) > F('.20')
assert (1-d)**2-H**2-gap > F('.99909')
assert 1/a0hi**2-E*(2+E)-gap > F('.00486')
assert 1/amin**2+H**2+2*d+gap < F('.0522')
# Bdot = 1/a^2 + 2(e-H)^2 + B(u^2 - 4V - trace) - 2 Delta.
assert 1/amin**2+2*(E+H)**2+Bmax*(U**2+trace)+2*gap < F('.10')
assert 1/a0hi**2-Bmax*(4*E+trace)-2*gap > -F('.04')
print('Checked the channel integral, post-input clock and metric margins.')
