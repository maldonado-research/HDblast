"""Null rays between two receiver times in a reconstructed Vaidya–AdS metric."""
import argparse
import csv
from functools import lru_cache
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from math import exp, isfinite
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

if not __debug__:
    raise SystemExit('Keep assertions enabled.')

HERE = Path(__file__).resolve().parent
CENTER = 3.25
MASS = .08
LENGTHS = (.4, .2, .1, .05, .025, .0125)


def load(research):
    path = research/'HDBLAST_FINITE_CHANNEL_20261213'/'line.py'
    assert sha256(path.read_bytes()).hexdigest() == 'f626afb024cd07631112ac58690e9674b0a4d245191b65a671bac8768fa95ce6'
    spec = spec_from_file_location('line', path)
    line = module_from_spec(spec)
    spec.loader.exec_module(line)
    line.inputs = line.load(research)
    line.a0 = line.inputs['0-16384']['first_state'][0]
    assert line.Z == 1 and line.DELAY == 2
    return line


def shell(line, case, R, fine):
    """Reuse the finite-channel control through the first echo only."""
    pre, drive = line.pulse(case, fine)
    cut = pre[7,-1]
    y = pre[:,-1].copy()
    y[7] = 0.
    grids = (pre[7], np.linspace(cut,.05,2001 if fine else 1001),
             np.linspace(.05,2.,4001 if fine else 2001))
    steps = (cut/192, .0002, .02)
    old = [line.record(pre[7],pre,MASS,drive,None,0)[0]]
    for nodes,step in zip(grids[1:],steps[1:]):
        sol = line.interval(y,MASS,None,0,nodes[0],nodes[-1],step,fine)
        assert not sol.status
        y = sol.y[:,-1]
        old.append(line.record(nodes,sol.sol(nodes),MASS,0,None,0)[0])
    for nodes,step,echo in zip(grids,steps,old):
        sol = line.interval(y,MASS,echo,R,nodes[0],min(nodes[-1],1.51),step,fine)
        assert not sol.status
        y = sol.y[:,-1]

    @lru_cache(maxsize=16384)
    def state(s):
        assert 2+sol.t[0] <= s <= 2+sol.t[-1]
        n,H,phi,u,rho,mass,E,t,_ = sol.sol(s-2.)
        a = line.a0*exp(n)
        e = line.potential(phi,MASS)[0]+.5*u*u+rho
        B = 1+e-H
        M = a**4*(H*H+a**-2-e*(2+e))
        assert abs(M-mass) < 1e-8 and abs(e-E) < 1e-11
        assert B > 0 and a > 4.5 and M > 0 and rho > 0
        L = (line.port(phi)*u)**2
        de = -L-H*(3*u*u+4*rho)
        dH = a**-2-2*mass/a**4-(1+e)*(3*u*u+4*rho)-L
        return a, B, M, a*(de-dH), t, 3*u*u+4*rho

    return state


def shoot_pair(state, a0, ds, fine):
    """Independently shoot the inverse-radius and original-radius systems."""
    ell = ds/a0

    def optical(x, y):
        a,B,M,dB,_,_ = state(CENTER+ds*(x-.5))
        U = 1/a
        X,Y,_,_ = y
        w = U+ell**2*X
        W = B+ell*Y
        J = .5*(w+U)*(1-M*(w*w+U*U))
        return (Y+ell*(.5*Y*Y-J*X)/B, -(w-2*M*w**3)*W/B-dB,
                Y/B, ((J+dB)*X-.5*Y**2)/B**2)

    def radial(x, y):
        _,B,M,_,_,_ = state(CENTER+ds*(x-.5))
        r,q,_ = y
        return (ell/(2*B)*(1+r*r-(M+q*q)/r**2), ell*q/B*(r+(M-q*q)/r**3),
                ell*(q/(r*r*B)-1))

    first,Bi,_,_,ti,_ = state(CENTER-ds*.5)
    last,_,_,_,tf,_ = state(CENTER+ds*.5)

    def error(p, direct=False, dense=False):
        initial = (first,first*first*p,0.) if direct else (0.,p,0.,0.)
        sol = solve_ivp(radial if direct else optical, (0.,1.), initial, method='DOP853',
                        max_step=1/16 if fine else 1/8, rtol=3e-13 if fine else 3e-11,
                        atol=2e-16 if fine else 2e-14, dense_output=dense)
        assert sol.success
        if dense:
            return sol
        return sol.y[0,-1]-(last if direct else 0.)

    slope = brentq(error,-.1,.1,xtol=1e-15)
    ray = error(slope,dense=True)
    launch = brentq(lambda w:error(w,direct=True), Bi-.1, Bi+.1, xtol=1e-15)
    raw = error(launch,direct=True,dense=True)
    X,Y,A,C = ray.y[:,-1]
    r,q,delta = raw.y[:,-1]
    gain = ell**3*C
    assert gain > 0 and slope > 0 and Y < 0
    # Check the bulk side and the sign of the metric function along both shots.
    sample = np.arange(1,100)/100
    depth = []
    for x,xi,ri in zip(sample,ray.sol(sample)[0],raw.sol(sample)[0]):
        a,_,M,_,_,_ = state(CENTER+ds*(x-.5))
        rt = 1/(1/a+ell**2*xi)
        for radius in (ri,rt):
            assert 0 < radius < a and 1+radius**2-M/radius**2 > 0
        depth.append(a-rt)
    a,_,_,_,_,enthalpy = state(CENTER)
    target = (a*enthalpy)**2
    row = dict(ds=ds, shell_angle=ell, elapsed=tf-ti, gain=gain, scaled=24*C,
               predicted=target, relative=24*C/target-1, launch=Bi+ell*slope,
               sampled_inward_depth=max(depth))
    checks = [abs(X), abs(r-last), abs(launch-(Bi+ell*slope)),
              abs(A/(ell*C)-1), abs(delta/gain-1)]
    return row, np.array(checks)


def run(line):
    rows = []
    residual = np.zeros(5)
    refinement = 0.
    for case in sorted(line.inputs):
        for R in (-.3,.3):
            shell_pair = [shell(line,case,R,fine) for fine in (False,True)]
            prev = None
            for ds in LENGTHS:
                coarse, checks = shoot_pair(shell_pair[0],line.a0,ds,False)
                row, checkfine = shoot_pair(shell_pair[1],line.a0,ds,True)
                residual = np.maximum(residual,np.maximum(checks,checkfine))
                refinement = max(refinement,abs(row['gain']/coarse['gain']-1))
                if prev is not None:
                    assert 3.9 < prev/row['relative'] < 4.1
                prev = row['relative']
                rows.append(dict(case=case,R=R,**row))
            assert abs(prev) < 2e-6
    print('Endpoint errors in scaled X, radius and angular launch, relative gain checks',residual)
    print('Largest relative gain change under simultaneous solver refinement',refinement)
    assert np.all(residual < [1e-11,1e-12,1e-11,1e-6,.005])
    assert refinement < 1e-6 and len(rows)==48
    records = {(r['case'],r['R'],r['ds']):r for r in rows}
    grid = max(abs(r['gain']/records[(r['case'][0]+'-8192',r['R'],r['ds'])]['gain']-1)
               for r in rows if r['case'].endswith('16384'))
    print('Largest relative gain change between input resolutions',grid)
    assert grid < .001
    return rows


def validate(rows, path):
    with path.open(newline='') as f:
        reference = list(csv.DictReader(f))
    assert len(rows) == len(reference)
    for row, expected in zip(rows,reference):
        assert row.keys() == expected.keys() and row['case'] == expected['case']
        for key, val in row.items():
            if key != 'case':
                scale = 1. if key in ('R','relative') else abs(val)
                assert isfinite(val) and abs(val-float(expected[key])) < 1e-7*scale


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research',type=Path,default=HERE.parent)
    parser.add_argument('--write',type=Path)
    args = parser.parse_args()
    rows = run(load(args.research))
    if args.write:
        with args.write.open('w',newline='') as f:
            writer = csv.DictWriter(f,list(rows[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    validate(rows, args.write or HERE/'rays.csv')
    print('Checked 48 null-ray comparisons.')
