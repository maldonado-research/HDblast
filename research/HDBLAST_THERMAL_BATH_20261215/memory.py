"""Finite correlation of the imposed random force at fixed retarded response."""
import csv
from math import exp, expm1, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.signal import lfilter


def convolve(f, h, rate):
    """White, stationary OU and empty OU power for a linear interpolant in reverse time."""
    z = h*rate
    a = -expm1(-z)
    # Exact exponential filtering of each segment with initial filtered value 0.
    d = np.diff(f)
    y = np.r_[0., lfilter([1.], [1., -exp(-z)], a*f[:-1] + (1.-a/z)*d)]
    mean = f[:-1]+.5*d
    white = h*np.sum(mean**2 + d*d/12)
    mean_y = mean - np.diff(y)/z
    # Integrate f*y = f*f - f*y'/rate by parts.
    stationary = white - (f[-1]*y[-1] - np.sum(d*mean_y))/rate
    empty = stationary - y[-1]**2/(2*rate)
    assert 0 < empty <= stationary < white
    return white, stationary, empty


def backward(B, mode, ti, tf, Hstar, flat, history):
    """Flat-gauge adjoint. Scale out g/(6 pi^2 ell^(3/2))."""
    def system(t):
        z,u,w,A = B.state(t)
        return flat.response(z,u,w,exp(mode-A),B.m,B.g)

    sol = solve_ivp(lambda t,y: -system(t)[0].T@y, (tf,ti), system(tf)[2],
                    method='DOP853', rtol=2.e-11, atol=1.e-15, dense_output=True)
    assert sol.success
    t = np.linspace(tf, ti, 2**15+1)
    _,u,w,A = B.early.sol(t)
    _,p,d,_ = sol.sol(t)
    f = (p-u*d)*np.sqrt(np.exp(3*(mode-A))*history.theta(w)/Hstar)
    return f, (tf-ti)*Hstar/(len(t)-1)


def forward(B, mode, ti, tf, Hstar, history):
    """Newtonian-gauge forward covariances for two stationary OU rates."""
    rates = np.array([.25, 10.])[:,None]
    F,v,D,Q,psi = np.eye(5)

    def rhs(t, data):
        z,u,w,A = B.state(t)
        H = history.hubble(z,u,w)
        k = exp(mode-A)
        potential = -H*psi - 3*(Q-u*F)
        M = np.stack([
            v,
            -(3*H+B.g)*v - (k*k+B.m**2)*F + 4*u*potential + (2*B.m*z-B.g*u)*psi,
            -4*H*D + k*k*Q + 4*w*potential + 2*B.g*u*v - B.g*u*u*psi,
            -3*H*Q - D/3 - (4*w/3)*psi - B.g*u*F,
            potential,
        ])
        b = (v-u*D)*sqrt(Hstar*k**3*history.theta(w))
        C = data[:50].reshape(2,5,5)
        cross = data[50:].reshape(2,5)
        half = M@C + b[None,:,None]*cross[:,None,:]
        dcross = cross@M.T + rates*(.5*b - Hstar*cross)
        return np.r_[(half+half.transpose(0,2,1)).ravel(), dcross.ravel()]

    sol = solve_ivp(rhs, (ti,tf), np.zeros(60), method='DOP853',
                    rtol=5.e-11, atol=1.e-17)
    assert sol.success
    C = sol.y[:50,-1].reshape(2,5,5)
    z,u,w,A = B.state(tf)
    read = psi - history.hubble(z,u,w)*(Q-u*F)/(u*u+4*w/3)
    return read@C@read


def measure(B, c, history, flat):
    ell = history.MPL*c['L_m']/history.HC
    mode = B.logk(c['L_m'])
    ti, ts, tf = [B.clock(mode,x) for x in (5.,1.,.001)]
    z,u,w,_ = B.state(ts)
    H = history.hubble(z,u,w)
    X = history.theta(w)*sqrt(ell)/H
    assert abs(X/c['T_over_H']-1) < 1e-7
    f,h = backward(B, mode, ti, tf, H, flat, history)
    assert f[0] == 0.
    values = {}
    for stride in (1, 2):
        def test(rate):
            return convolve(f[::stride], h*stride, rate)
        white = test(1.)[0]
        threshold = brentq(lambda a: test(a)[1]/white-.99, .25, 1e4)
        profile = dict(zip(('rate025','rate1','rate10','rate100','rateT'),
                           [test(a)[1]/white for a in (.25, 1., 10., 100., X)], strict=True))
        profile.update(empty1=test(1.)[2]/white, emptyT=test(X)[2]/white, rate99=threshold)
        profile["edge"] = f[-1]**2/(2*white)
        # Check the 1/rate term from starting the integral at a finite time.
        assert abs(1e6*(1-test(1e6)[1]/white)-profile["edge"]) < 1e-5
        if stride == 1:
            values = profile
            W = white
        else:
            for key,value in profile.items():
                assert abs(value/values[key]-1) < 1.e-6, (key,value,values[key])
    alt = forward(B,mode,ti,tf,H,history)
    for power,key in zip(alt,('rate025','rate10'),strict=True):
        assert abs(power/(W*values[key])-1) < 1.e-7, (power,W,values)
    assert abs(W*B.g/(6*pi*pi*ell**1.5*c['kicks'])-1) < 1.e-7
    share = c['kicks']/c['As']
    return dict(g=B.g, thermal=int(c['thermal']), T_over_H=X, kick_share=share,
                **values, totalT=1-share*(1-values['rateT']))


def run(previous_dir):
    """Return eight primary examples in calibration.csv order."""
    prior = Path(previous_dir)
    sys.path.insert(0,str(prior))
    try:
        import flat, history
    finally:
        sys.path.pop(0)
    for module in (flat,history):
        assert Path(module.__file__).resolve().parent == prior.resolve()
    def records(name):
        with (prior/(name+'.csv')).open() as src:
            for row in csv.DictReader(src):
                if row['case']=='0-16384' and row['n']=='7' and row['m']=='0.02':
                    yield {k:float(v) for k,v in row.items() if k!='case'}

    matches = {r['g']:r for r in records('match')}
    histories = {}
    rows = []
    for c in records('calibration'):
        if c['start'] != 5.:
            continue
        g = c['g']
        if g not in histories:
            histories[g] = history.History(matches[g])
        rows.append(measure(histories[g],c,history,flat))
    assert len(rows) == 8
    return rows
