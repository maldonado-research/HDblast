"""Necessary charge capacity when extending the leading laws beyond a pivot."""
import csv
from math import pi, sqrt
import sys
from scipy.optimize import brentq
import hierarchy


def G(t):
    return t/(1+2*t)**1.5


def weight(B, time):
    z, u, w, _ = B.state(time)
    return sqrt((z*z+u*u+2*w)*w)


def test(B, pivot_time, t0):
    """Ratio of maximum available G to required G, and a bracketed equality."""
    assert 0 < t0 < 1 and 0 < pivot_time < B.end
    critical = weight(B, pivot_time)*G(t0)/G(1.)
    end = weight(B, B.end)/critical
    stop = B.end
    if end < 1:
        stop = brentq(lambda time: weight(B, time)/critical-1, pivot_time, B.end)
        assert abs(weight(B, stop)/critical-1) < 1.e-9
    z, u, w, A = B.state(stop)
    eps = (3*u*u+4*w)/(z*z+u*u+2*w)
    return dict(G_end=end, G_crossed=int(end < 1),
                G_remaining=B.log_end-A if end < 1 else 0., G_eps=eps)


def run(previous_dir):
    sys.path.insert(0, str(previous_dir))
    import history
    with (previous_dir/'match.csv').open() as f:
        row = next(r for r in csv.DictReader(f) if r['case']=='0-16384'
                   and float(r['m'])==.02 and float(r['g'])==.30 and int(r['n'])==7)
    B = history.History({k: v if k=='case' else float(v) for k,v in row.items()})
    with (previous_dir/'calibration.csv').open() as f:
        cases = [r for r in csv.DictReader(f) if float(r['start'])==5
                 and all(r[k]==row[k] for k in ('case','m','g','n'))]
    assert len(cases) == 2
    data = []
    for case in cases:
        length = float(case['L_m'])
        tp = B.clock(B.logk(length), 1.)
        z, u, w, A = B.state(tp)
        H = history.hubble(z, u, w)
        Q = B.g/(3*H)
        J = 4*w*(history.MPL*length/history.HC)**2/(pi*H)**4
        floor = 10**2*sqrt(2*Q/(3*J))/hierarchy.B
        tmin = brentq(lambda t: hierarchy.charge(t)-floor, 0., hierarchy.T_FREE)
        check = brentq(lambda time: B.state(time)[3]-A-48., tp, B.end)
        for t in (tmin, 1/9):
            assert J*hierarchy.density(t)/1.e4 >= hierarchy.D**-3
            assert hierarchy.charge(t) >= floor*(1-1.e-9)
            out = test(B,tp,t)
            ratio = weight(B,check)*G(1.)/(weight(B,tp)*G(t))
            assert out['G_crossed'] and ratio < 1
            data.append(dict(thermal=int(case['thermal']),t=t,
                             after_pivot=B.log_end-A-out['G_remaining'], G_48=ratio) | out)
    return data
