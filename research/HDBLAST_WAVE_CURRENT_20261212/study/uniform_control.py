"""Uniform SU(2) comparison on the first ascent. See uniform_control.md."""
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

import numpy as np

PRIOR = Path(__file__).resolve().parent.parent/'base/research/HDBLAST_GAUGE_HEATING_20261212'
uniform = run_path(str(PRIOR/'uniform.py'))


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def bounds():
    """Check rational inequalities for the feedback bootstrap and thermal floor."""
    uniform['threshold']()
    lo, hi = Q('3.14159'), Q('3.14160')
    alpha, kappa, K = Q('.05'), Q('1e-5'), 1000
    ML = Q('2.435e18')*Q('50e-6')/Q('1.973269804e-16')
    # B^8 is proportional to 1/pi^2 at fixed K. c = 1/(2 g^2 (M4 L)^2).
    def b8(pi):
        return (6*alpha**2*K/(4*pi**2*kappa))**4 * ML**2 * (16*pi**2/180)**3
    B, c = Q('5.21e9'), Q('2.1e-60')
    need(Q('5.20e9')**8 < b8(hi) < b8(lo) < B**8, 'B bracket')
    need(1/(8*lo*alpha*ML**2) < c, 'uniform normalization')
    need(Q('5.20e9') < run_path(str(PRIOR/'vacuum.py'))['bound'](K)['coupling'] < B,
         'archived B')
    amin, amax, h, t, W = map(Q, ('4.69', '4.71', '.05', '.011', '1.5'))
    xi = (Q('1.1')**2-1)**2/2
    e0, e = Q('1e-60'), Q('.015')
    need(xi == Q('.02205') and c*xi/amin**4 < e0, 'initial seed')

    # At the first exit, use |da/dt| <= amax h and integrated material conservation.
    need(amax*h*t < Q('.009'), 'radius margin')
    F = W/amin**3
    L = e0+F+6*h*t*e
    need(L < Q('.01460') < e, 'energy margin')
    H = Q('.001')+t*(1/amin**2+2*h*h+4*e+2*e**2+6*(1+e)*e)+F+Q('.01460')
    need(H < Q('.033') < h, 'junction margin')

    # Apply the original crossing argument with effective drive A/26, coupling 26 B.
    m = 26
    r = c*(m*B)**4/(2*amin**4)
    tv_gauge = t*amax*B*r
    need(tv_gauge < Q('2e-10'), 'reaction variation')
    need(95**5*10 < 151**5 and t*F < Q('.01265')**2, 'incident impulse')
    variation = 4*amax*(151*Q('.01265')+h*Q('.0012')) + 2*tv_gauge
    need(variation < 36 and Q(36,m) < Q('1.48'), 'rescaled drive variation')
    need(r < Q('7.32e-19') and r/m**4 < Q('1.6e-24'), 'density bounds')
    need(Q(5_770_000_000,m**4) > 12600, 'small bias comparison')

    db = json.loads((PRIOR/'results.json').read_text())['runs']
    targets = [Q('1e-4')*Q(str(db[f'16384-{mix}-main']['cut']['u']))**2/2
               for mix in (0,1)]
    need(min(targets) > Q('7.54e-8') > Q('7.32e-19')*10**11, 'energy target')
    return dict(targets=list(map(float,targets)), r_feedback_upper=7.32e-19,
                r_cold_upper=1.6e-24, bias_gap_feedback_lower=12600)


def control(n, mix):
    history = run_path(str(PRIOR/'launch.py'))['run'](n,mix,True)['history']
    t,a,W,phi,H,u = history[:,[1,2,13,15,16,17]].T
    variation, after = uniform['check'](history)
    need(np.isfinite(history).all() and t[0] == phi[0] == u[0] == W[0] == 0
         and 4.699 <= a[0] <= 4.701 and abs(H[0]) <= .001 and max(t) <= .011
         and max(W) <= 1.5 and min(u) >= 0 and min(phi) >= 0 and max(phi) <= .0012
         and min(a) >= 4.69 and max(a) <= 4.71 and max(abs(H)) < .05,
         'cold control assumptions')
    need(variation < (1.47410,1.46534)[mix] and after > (.18703,.18168)[mix],
         'cold control table')
    return dict(n=n,mix=mix,duration=t[-1],incident=W[-1],
                variation=variation,au_after_one_percent=after)


if __name__ == '__main__':
    print(json.dumps(bounds(), sort_keys=True),flush=True)
    for n in (4096,8192):
        for mix in (0,1):
            print(json.dumps(control(n,mix),sort_keys=True),flush=True)
