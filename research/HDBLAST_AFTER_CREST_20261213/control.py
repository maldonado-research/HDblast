"""No-wave scalar and radiation control. See control.md for hypotheses."""
import argparse
import csv
from fractions import Fraction as R
from functools import lru_cache
from hashlib import sha256
import json
from math import exp, isfinite, log, sqrt
from pathlib import Path
from zipfile import ZipFile

from scipy.integrate import solve_ivp

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent
P, D, W = .01272, .0012, .00003
Q_MIN = 1.519274016e15


def load(research):
    with ZipFile(research/'HDBLAST_PAIR_SOURCE_20261213'/'previous'/'inputs.zip') as ar:
        raw = ar.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    return json.loads(raw)['inputs']


def port(phi):
    x = 1e6*phi
    return 95*(x*x+.01)**(-.1)/(1+(x/69)**2)


def potential(phi, m):
    if phi <= D or m is None:
        x = phi/D
        return P*x*x*(3-2*x), 6*P/D*x*(1-x)
    z = (phi-D)/W
    if z < 1:
        S, Sp = W*z**3*(1-.5*z), z*z*(3-2*z)
    else:
        S, Sp = phi-D-.5*W, 1.
    v = sqrt(2*P)-m*S
    return .5*v*v, -m*Sp*v


def minimum(m):
    return D+.5*W+sqrt(2*P)/m


def rhs(z, g, m, j=0.):
    n, h, phi, u, r, mass, ledger = z
    a = a0*exp(n)
    b = port(phi)
    F, L = j*j, (j-b*u)**2
    V, slope = potential(phi, m)
    e = V+.5*u*u+r
    k = 3*u*u+4*r
    return (h, a**-2-2*mass/a**4-(1+e)*k-F-L, u, 2*b*j-(3*h+b*b+g)*u-slope,
            g*u*u-4*h*r, -2*a**4*((1+e+h)*F-(1+e-h)*L), F-L-h*k)


def defect(z, m):
    n, h, phi, u, r, mass, ledger = z
    a = a0*exp(n)
    e = potential(phi, m)[0]+.5*u*u+r
    assert mass > 0 and r >= 0 and 1+a**-2-mass/a**4 > 0
    return max(abs(h*h+a**-2-e*(2+e)-mass/a**4), abs(e-ledger))


def step(z, g, dt, i, j):
    """One RK4 step on a single linear segment or subsegment."""
    def add(z, d, t):
        return tuple(a+t*b for a, b in zip(z, d))
    k = rhs(z, g, None, i)
    l = rhs(add(z, k, dt*.5), g, None, (i+j)*.5)
    m = rhs(add(z, l, dt*.5), g, None, (i+j)*.5)
    n = rhs(add(z, m, dt), g, None, j)
    return tuple(a+dt/6*(b+2*(c+d)+e) for a,b,c,d,e in zip(z,k,l,m,n))


def pulse(case, g, fine):
    data = inputs[case]
    a, h, phi, u = data['first_state'][:4]
    assert a == a0 and phi == u == 0
    z = (0., h, phi, u, 0., data['crossings']['contact']['mass'], 0.)
    knots = data['incident']
    err = defect(z, None)
    for (t,i), (s,j) in zip(knots, knots[1:]):
        if fine:
            z = step(z, g, (s-t)*.5, i, (i+j)*.5)
            z = step(z, g, (s-t)*.5, (i+j)*.5, j)
        else:
            z = step(z, g, s-t, i, j)
        assert z[1] < 0 and z[2] < D
        err = max(err, defect(z, None))
    assert z[3] > 0 and z[1] < -.013058
    return z, err


def advance(z, g, m, t, stop, step_size, targets, fine):
    def event(fn, direction):
        def hit(x, z):
            return fn(z)
        hit.terminal = True
        hit.direction = direction
        return hit
    events = [event(fn, s) for fn,s in targets.values()]
    sol = solve_ivp(lambda x,y: rhs(y, g, m), (t,stop), z, method='DOP853',
                    rtol=2e-13 if fine else 1e-11, atol=1e-16 if fine else 1e-14,
                    max_step=step_size/(2 if fine else 1), events=events)
    assert sol.success
    if 'maximum' in targets:
        assert min(sol.y[1]) > -1e-10
    else:
        assert max(sol.y[1]) < 1e-10
    tag = next((name for name,times in zip(targets, sol.t_events) if len(times)), 'cut')
    return tag, sol.t[-1], tuple(sol.y[:,-1]), max(defect(w, m) for w in sol.y.T)


@lru_cache(None)
def climb(case, g, fine):
    z, err = pulse(case, g, fine)
    targets = {'crest': (lambda z:z[2]-D, 1), 'stall': (lambda z:z[3], -1)}
    tag, t, z, res = advance(z, g, None, 0, .15, .0002, targets, fine)
    assert tag != 'cut' and z[1] < 0
    return tag, t, z, max(err, res)


def rejection(z, m):
    """Remaining scalar travel before gravity precludes a first turn."""
    n, h, phi, u, r, mass, _ = z
    a = a0*exp(n)
    V = potential(phi, m)[0]
    e = V+.5*u*u+r
    delta, q = a**-2-4*V-2*V*V, mass/a**2
    assert 0 < q < 1 and delta > 0 and h < 0 and u > 0 and D+W < phi < minimum(m)
    length = sqrt(2*e)*(sqrt((h*h+delta*(1-q))/q)+h)/(h*h+delta)
    space = minimum(m)-phi
    assert length < space
    return length, space


def late_constants():
    """Arithmetic behind the conditional continuation for m=.08."""
    a, b, m, H = map(R, ('.004', '.005', '.08', '.001'))
    g, G = R('1.42'), R('1.44')
    e, w, f = R('1e-8'), R('1e-12'), R('1e-11')
    assert e*(2+e)+e*w+2*(1+e)*e < H**2
    # phi>1 so b(phi)^2 <= 95^2 (69/10^6)^4.
    assert R(95)**2*R(69,10**6)**4 < w
    assert (G+3*H+w-a)*a < m*m < (g-b)*b
    assert (m*m+b*b)/(m*m+a*a) < R('1.002')
    heating = G*b*b*2/(m*m*(2*a-4*H))
    assert 0 < heating < 3 and 1+3*f < (1+R('8e-12'))**4
    assert w+2*(1+e)*w*3*f/g < 2*w
    cap = (2+e)*(1+(3+R('1.002'))*f)+2*w
    assert cap < 2*(1+R('3e-9'))**2


def late(z, g, m, fine):
    """Use the positive constraint root after 25. Integrate H separately as a check."""
    n, h, phi, u, r, mass, _ = z
    d = minimum(m)-phi
    v0 = (n, log(d), u/d, log(r), log(mass)-4*(log(a0)+n), h)

    def state(y):
        n, f, v, ell, k, _ = y
        d = exp(f)
        phi, u, r, w = minimum(m)-d, v*d, exp(ell), exp(k)
        e = .5*(m*m+v*v)*d*d+r
        h = sqrt(e*(2+e)+w-exp(-2*n)/a0**2)
        assert phi > D+W and v > 0 and h > 0
        return h, phi, u, r, w, e

    def rate(t, y):
        h, phi, u, r, w, e = state(y)
        b2, v = port(phi)**2, y[2]
        return (h, -v, m*m-(3*h+g+b2-v)*v, g*u*u/r-4*h,
                2*(1+e-h)*b2*u*u/w-4*h,
                exp(-2*y[0])/a0**2-2*w-(1+e)*(3*u*u+4*r)-b2*u*u)

    def equality(t, y):
        h, phi, u, r, w, e = state(y)
        return 2*r-e

    sol = solve_ivp(rate, (25.,5000.), v0, rtol=1e-12 if fine else 3e-11,
                    atol=1e-14 if fine else 1e-13, method='DOP853' if fine else 'LSODA',
                    events=equality)
    assert sol.success and len(sol.t_events[0]) == 1
    err = max(abs(state(y)[0]-y[-1]) for y in sol.y.T)
    y = sol.y[:,-1]
    h, phi, u, r, w, e = state(y)
    n = y[0]
    Q = a0*exp(n)*r**.25
    assert err < 1e-8 and r/e > .5
    if m == .08 and 1.42 <= g <= 1.44:
        assert 0 < e < 1e-8 and 0 < w/r < 1e-12 and Q > 1e14
        assert phi > 1 and 0 < .5*(m*m+y[2]**2)*exp(2*y[1])/r < 1e-11
        assert .004 < y[2] < .005
    return dict(equality=sol.t_events[0][0], n5000=n, share5000=r/e, Q5000=Q), err


def control(case, g, m, fine):
    tag, t, z, err = climb(case, g, fine)
    row = dict(case=case, gamma=g, m='cubic' if m is None else m, ascent=t,
               phi_ascent=z[2], u_ascent=z[3])
    if tag == 'stall':
        assert z[2] < D
        return dict(row, outcome='stall'), err, 0.
    assert z[3] > 0
    if m is not None:
        tag, t, z, res = advance(z, g, m, t, .2, .0001, {'gate': (lambda z:z[2]-D-W, 1)}, fine)
        assert tag == 'gate'
        err = max(err, res)
    last = 1.5*D if m is None else minimum(m)
    targets = {'bounce': (lambda z:z[1], 1), 'end': (lambda z:z[2]-last, 1),
               'blocked': (lambda z:z[1]+.03, -1)}
    tag, t, z, res = advance(z, g, m, t, 20, .0002 if m is None else .08, targets, fine)
    err = max(err, res)
    row.update(event_time=t, event_radius=exp(z[0]), event_H=z[1])
    if tag == 'end':
        assert m is None and z[1] < -.013 and z[3] > 0 and port(last)**2 < .0011
        return dict(row, outcome='cubic_zero'), err, 0.
    if tag == 'blocked':
        length, space = rejection(z, m)
        return dict(row, outcome='blocked', bound=length, to_min=space), err, 0.
    assert tag == 'bounce' and rhs(z,g,m)[1] > 0 and t > 2.72817
    assert .9401 < exp(z[0]) < .9831
    tag, t, z, res = advance(z, g, m, t, 25, .08, {'maximum': (lambda z:z[1], -1)}, fine)
    err = max(err, res)
    if tag == 'maximum':
        assert rhs(z,g,m)[1] < 0
        return dict(row, outcome='recollapse', maximum=t), err, 0.
    assert t == 25. and z[1] > 0
    data, gap = late(z, g, m, fine)
    status = 'above' if data['Q5000'] >= Q_MIN else 'below'
    return dict(row, outcome=status, **data), err, gap


# Rows were selected after exploratory runs. Outcome strings use label order 0,1.
DESIGN = [
    (0, .05, 'blocked'), (0, .08, 'blocked'),
    (.60, .05, 'recollapse'),
    (1, None, 'cubic_zero'), (1, .05, 'above'), (1, .08, 'blocked'),
    (1.30, .08, 'recollapse'), (1.42, .08, 'recollapse above'),
    (1.43, .08, 'below above'), (1.44, .08, 'above'),
    (2, .05, 'above stall'), (2, .08, 'above stall'), (3, .05, 'stall'),
]


def distance(a, b):
    assert a.keys() == b.keys()
    err = 0.
    for key, x in a.items():
        y = b[key]
        if isinstance(x, str):
            assert x == y
        else:
            assert isfinite(x) and isfinite(y)
            err = max(err, abs(x-y)/max(1, abs(x)))
    return err


def run():
    rows = []
    residual = drift = update = grid = 0.
    for case in sorted(inputs):
        for g, m, expected in DESIGN:
            coarse, err, gap = control(case, g, m, False)
            row, err2, gap2 = control(case, g, m, True)
            residual, drift = max(residual, err, err2), max(drift, gap, gap2)
            update = max(update, distance(row, coarse))
            assert row['outcome'] == (expected.split()*2)[int(case[0])]
            rows.append(row)
    by_key = {(r['case'],r['gamma'],r['m']):r for r in rows}
    for r in rows:
        if r['case'].endswith('8192'):
            partner = by_key[(r['case'][0]+'-16384',r['gamma'],r['m'])]
            grid = max(grid, distance(dict(partner, case=r['case']), r))
    print('Through 25, max absolute constraint or ledger residual', residual)
    print('After 25, max absolute expansion rate discrepancy', drift)
    print('Largest scaled output changes on solver and input refinement', update, grid)
    assert residual < 1e-9 and drift < 1e-8 and update < 1e-6 and grid < .01
    return rows


def compare(rows, path):
    with path.open(newline='') as f:
        saved = list(csv.DictReader(f))
    assert len(saved) == len(rows) == 52
    for a, b in zip(rows, saved):
        assert set(a) == {k for k in b if b[k]}
        assert distance(a, {k: b[k] if isinstance(v,str) else float(b[k])
                            for k,v in a.items()}) < 1e-7


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research', type=Path, default=HERE.parent)
    parser.add_argument('--write', type=Path)
    opts = parser.parse_args()
    inputs = load(opts.research)
    a0 = inputs['0-16384']['first_state'][0]
    late_constants()
    rows = run()
    if opts.write:
        columns = list(dict.fromkeys(k for row in rows for k in row))
        with opts.write.open('w', newline='') as f:
            writer = csv.DictWriter(f, columns, lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    compare(rows, opts.write or HERE/'control.csv')
    print('Verified 52 scalar and radiation controls.')
