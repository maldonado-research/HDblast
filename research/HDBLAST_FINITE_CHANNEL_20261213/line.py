"""Finite lossless channel. Run with assertions enabled. See line.md."""
import argparse
import csv
from functools import lru_cache
from hashlib import sha256
import json
from math import exp, isfinite, sqrt
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline, PPoly

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

HERE = Path(__file__).resolve().parent
P, D, W = .01272, .0012, .00003
DELAY, Z = 2., 1.


def load(research):
    with ZipFile(research/'HDBLAST_PAIR_SOURCE_20261213'/'previous'/'inputs.zip') as ar:
        raw = ar.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    return json.loads(raw)['inputs']


def port(phi):
    x = 1e6*phi
    return 95*(x*x+.01)**(-.1)/(1+(x/69)**2)


def potential(phi, m):
    if phi <= D:
        x = phi/D
        return P*x*x*(3-2*x), 6*P/D*x*(1-x)
    z = (phi-D)/W
    if z < 1:
        S, Sp = W*z**3*(1-.5*z), z*z*(3-2*z)
    else:
        S, Sp = phi-D-.5*W, 1.
    v = sqrt(2*P)-m*S
    return .5*v*v, -m*Sp*v


def rhs(y, m, j=0., back=0.):
    # Proper time rates. Entry 7 is the conformal clock during the input.
    n, H, phi, u, r, M, E, clock, G = y
    alpha = exp(n)
    a = a0*alpha
    b = port(phi)
    v = alpha*u
    F, L = j*j, (j-b*u)**2
    V, slope = potential(phi, m)
    e = V+.5*u*u+r
    k = 3*u*u+4*r
    h = Z*(v-2*back)/alpha**4
    return (H, a**-2-2*M/a**4-(1+e)*k-F-L, u, 2*b*j-(3*H+b*b)*u-slope-h,
            h*u-4*H*r, -2*a**4*((1+e+H)*F-(1+e-H)*L), F-L-H*k,
            1/alpha, Z*(v-back)**2/alpha)


def step(y, dt, i, j):
    def add(y, k, t):
        return tuple(a+t*b for a,b in zip(y,k))
    k = rhs(y, None, i)
    l = rhs(add(y,k,dt*.5), None, (i+j)*.5)
    m = rhs(add(y,l,dt*.5), None, (i+j)*.5)
    n = rhs(add(y,m,dt), None, j)
    return tuple(a+dt/6*(b+2*(c+d)+e) for a,b,c,d,e in zip(y,k,l,m,n))


@lru_cache(None)
def pulse(case, fine):
    data = inputs[case]
    a, H, phi, u = data['first_state'][:4]
    assert a == a0 and phi == u == 0
    y = (0., H, phi, u, 0., data['crossings']['contact']['mass'], 0., 0., 0.)
    knots = data['incident']
    history, amplitudes = [y], [0.]
    for (t,i), (s,j) in zip(knots, knots[1:]):
        if fine:
            y = step(y, (s-t)*.5, i, (i+j)*.5)
            history.append(y)
            amplitudes.append((i+j)*.5)
            y = step(y, (s-t)*.5, (i+j)*.5, j)
        else:
            y = step(y, s-t, i, j)
        history.append(y)
        amplitudes.append(j)
    a = np.array(history).T
    assert a[1].max() < 0 and a[2].max() < D and a[7,-1] < .01
    return a, np.array(amplitudes)


def interval(y, m, old, R, start, end, step_size, fine):
    def rate(x, y):
        alpha = exp(y[0])
        back = R*float(old(x)) if R else 0.
        q = rhs(y,m,back=back)
        # Now use a local conformal clock with the proper time after cutoff in entry 7.
        return [v*alpha for v in q[:7]]+[alpha, q[8]*alpha]

    def bounce(x,y):
        return y[1]

    def blocked(x,y):
        return 1.01*(a0*exp(y[0]))**2-y[5]

    bounce.direction = 1
    blocked.direction = -1
    bounce.terminal = blocked.terminal = True
    sol = solve_ivp(rate, (start,end), y, dense_output=True, method='DOP853',
                    rtol=2e-12 if fine else 2e-10, atol=2e-15 if fine else 2e-13,
                    max_step=step_size/(2 if fine else 1), events=[bounce, blocked])
    assert sol.success and sol.y[1].max() < 1e-10
    return sol


def record(grid, y, m, j, old, R):
    # Cubic Hermite history on an aligned grid, split at the end of the input.
    n, H, phi, u, r, mass, E, clock, G = y
    alpha = np.exp(n)
    a = a0*alpha
    v = alpha*u
    b = port(phi)
    V, slope = np.array([potential(z,m) for z in phi]).T
    e = V+.5*u*u+r
    back = R*old(grid) if R else 0.
    p = v-back
    h = Z*(v-2*back)/alpha**4
    dv = alpha**2*(2*b*j-(2*H+b*b)*u-slope-h)
    dp = dv-R*old(grid,1) if R else dv
    interp = CubicHermiteSpline(grid, p, dp)
    # Integrate the square of the cubic exactly apart from floating arithmetic.
    coeff = np.zeros((7,len(grid)-1))
    for i in range(4):
        for k in range(4):
            coeff[i+k] += Z*interp.c[i]*interp.c[k]
    antiderivative = PPoly(coeff, grid).antiderivative()
    defect = max(np.max(abs(H**2+a**-2-e*(2+e)-mass/a**4)), np.max(abs(e-E)))
    assert np.min(r) >= 0 and np.min(mass) > 0 and np.min(1+a**-2-mass/a**4) > 0
    return interp, antiderivative, defect, np.min(alpha**4*r), np.min(Z*v*(v-2*back))


def track(case, m, R, fine, history):
    pre, amplitudes = pulse(case, fine)
    cutoff = pre[7,-1]
    y = pre[:,-1].copy()
    y[7] = 0.
    grid_list = [pre[7], np.linspace(cutoff,.05,2001 if fine else 1001),
                 np.linspace(.05,DELAY,4001 if fine else 2001)]
    step_sizes = [cutoff/192, .0002, .02]
    def snapshot(state, s, t):
        n,H,phi,u,r,*_ = state
        if fine and case.endswith('16384'):
            history.append(dict(case=case,m=m,R=R,s=s,t=t,alpha=exp(n),H=H,phi=phi,
                                u=u,r=r,energy=exp(4*n)*r))
    snapshot(pre[:,0], 0., -inputs[case]['incident'][-1][0])
    snapshot(y, cutoff, 0.)
    previous = [None]*3
    old_power = [None]*3
    primitives = [None]*3
    defect = check = 0.
    floor = 1.
    total, minimum_rate = 0., 0.
    for k in range(12):
        current, power, functions = [], [], []
        for i, nodes in enumerate(grid_list):
            grid, old = nodes, previous[i]
            if k==0 and i==0:
                state = pre
                drive = amplitudes
                stopped = False
            else:
                sol = interval(y, m, old, R if k else 0, nodes[0], nodes[-1], step_sizes[i], fine)
                y = sol.y[:,-1]
                if i == 2:
                    for x in np.arange(1,41)/20:
                        if x < sol.t[-1] or (not sol.status and x == sol.t[-1]):
                            point = sol.sol(x)
                            snapshot(point, k*DELAY+x, point[7])
                drive = 0.
                stopped = sol.status == 1
                if stopped:
                    grid = np.r_[nodes[nodes < sol.t[-1]], sol.t[-1]]
                state = sol.sol(grid)
            interp, primitive, res, low, rate = record(grid, state, m, drive, old, R if k else 0)
            cumulative = primitive(grid)
            functions.append(primitive)
            defect = max(defect, res)
            minimum_rate = min(minimum_rate, rate)
            current.append(interp)
            power.append(cumulative)
            alpha = np.exp(state[0])
            integral = total+cumulative
            check = max(check, np.max(abs(integral-state[8])))
            window = sum(arr[-1] for arr in power[:-1])+cumulative
            if k and R:
                # End of past interval plus start of current interval.
                sample = old_power[i][:len(grid)]
                if stopped:
                    sample = sample.copy()
                    sample[-1] = primitives[i](grid[-1])
                window += sum(arr[-1] for arr in old_power[i:])-sample
            if not R:
                window = integral
            energy = state[4]*alpha**4
            check = max(check, np.max(abs(energy-window)))
            if R == -1:
                assert np.min(energy-Z*state[2]**2/DELAY) >= -1e-13
            assert np.max(state[1]) < 1e-10
            total += cumulative[-1]
            if k==0 and i==2:
                common = y.copy()
            if k:
                floor = min(floor, low)
            if stopped:
                tag = 'turn' if len(sol.t_events[0]) else 'blocked'
                n,H,phi,u,r,M,E,t,G = y
                if tag == 'turn':
                    assert rhs(y, m)[1] > 0
                else:
                    assert H < -.03 and M/(a0*exp(n))**2 > 1
                snapshot(y, k*DELAY+grid[-1], t)
                assert floor > 1e-4 and ((R and minimum_rate < -1e-5) or (not R and minimum_rate == 0))
                return dict(case=case,m=m,R=R,tag=tag,first_t=common[7],first_H=common[1],
                            first_phi=common[2],t=t,s=k*DELAY+grid[-1],alpha=exp(n),H=H,
                            phi=phi,u=u,r=r,energy=exp(4*n)*r), defect, check
        previous, old_power, primitives = current, power, functions
    raise ArithmeticError('No event before the final time')


def distance(a, b):
    assert a.keys() == b.keys()
    err = 0.
    for key, x in a.items():
        y = b[key]
        if isinstance(x, str):
            assert x == y
        else:
            assert isfinite(x) and isfinite(y)
            err = max(err, abs(x-y)/max(1,abs(x)))
    return err


def run():
    rows, history = [], []
    defect = ledger = update = grid = 0.
    for case in sorted(inputs):
        for m in (.05,.08):
            for R in (0,1,-1):
                coarse, err, bal = track(case, m, R, False, history)
                row, err2, bal2 = track(case, m, R, True, history)
                defect, ledger = max(defect,err,err2), max(ledger,bal,bal2)
                update = max(update, distance(row,coarse))
                assert (row['tag']=='turn') == (R == -1 or (R == 0 and m == .05))
                rows.append(row)
            for field in ('first_t','first_H','first_phi'):
                assert len({r[field] for r in rows[-3:]}) == 1
        print('Checked finite channels for', case, flush=True)
    by_key = {(r['case'],r['m'],r['R']):r for r in rows}
    for r in rows:
        if r['case'].endswith('8192'):
            fine = by_key[(r['case'][0]+'-16384',r['m'],r['R'])]
            grid = max(grid, distance(dict(fine,case=r['case']),r))
    print('Shell defect and line energy defect', defect, ledger)
    print('Endpoint changes under solver and input refinement', update, grid)
    assert defect < 1e-9 and ledger < 1e-8 and update < 1e-6 and grid < .001
    return rows, history


def save_or_check(rows, name, output):
    path = (output or HERE)/name
    if output:
        with path.open('w', newline='') as f:
            writer = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with path.open(newline='') as f:
        saved = list(csv.DictReader(f))
    assert len(saved)==len(rows)
    for a, b in zip(rows,saved):
        assert distance(a,{k: b[k] if isinstance(v,str) else float(b[k])
                           for k,v in a.items()}) < 1e-7


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research', type=Path, default=HERE.parent)
    parser.add_argument('--output', type=Path)
    opts = parser.parse_args()
    inputs = load(opts.research)
    assert set(inputs)=={f'{i}-{k}' for i in (0,1) for k in (8192,16384)}
    a0 = inputs['0-16384']['first_state'][0]
    rows, history = run()
    save_or_check(rows,'line.csv',opts.output)
    save_or_check(history,'line_history.csv',opts.output)
    print('Verified 24 outcomes and', len(history), 'history points.')
