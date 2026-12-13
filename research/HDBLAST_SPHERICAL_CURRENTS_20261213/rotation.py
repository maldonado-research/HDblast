"""Test angular sensitivity of Dirac scattering for a centered momentum."""
from pathlib import Path
from math import atan, hypot, log, tanh, exp, log1p, expm1, pi, sqrt
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parent
MU = .28611890789888017
Y = .045
ANGLES = np.array((0., .001, .1, .5, 1.))
C = 17.


def require(flag, item):
    if not flag:
        raise ArithmeticError(item)


def exact(T):
    """Straight Sauter pulse at the centered kinetic crossing."""
    a = pi * T * Y * T
    b = pi * T * hypot(MU, Y*T)
    return (exp(a-b)*expm1(-2*a)/expm1(-2*b))**2


def scattering(T, tolerance, frame, fixed_field):
    signed = np.r_[ANGLES, -ANGLES]

    def momentum(u):
        return Y*T*u*np.sinc(signed*u/pi) if fixed_field else Y*T*u

    beta = .5 * np.arctan2(momentum(1.)+np.zeros_like(signed), MU)
    start = np.array([np.sin(beta), np.cos(beta)], dtype=complex)
    stop = np.array([np.cos(beta), np.sin(beta)], dtype=complex)
    if not frame:
        rot = np.exp(.5j * np.array([1,-1])[:,None]*signed[None,:])
        start, stop = rot*start, np.conj(rot)*stop

    def rhs(s, psi):
        u = tanh(s/T)
        p = momentum(u)
        a, b = psi.reshape(2,-1)
        if frame:
            m = MU - .5*(1-u*u)/T*signed
            return -1j*np.array([m*a+p*b,p*a-m*b]).ravel()
        c = p*np.exp(1j*u*signed)
        return -1j*np.array([MU*a+np.conj(c)*b,c*a-MU*b]).ravel()

    sol = solve_ivp(rhs, (-C*T,C*T), start.ravel(), method='DOP853',
                    t_eval=[-2*T,0,2*T,C*T], rtol=tolerance, atol=.003*tolerance)
    require(sol.success and sol.t[-1] == C*T and np.isfinite(sol.y).all(), 'integration')
    val = sol.y.reshape(2,-1,4)
    norm = np.max(abs(np.sum(abs(val)**2, axis=0)-1))
    prob = abs(np.sum(np.conj(stop)*val[:,:,-1], axis=0))**2
    return prob.reshape(2,-1), float(norm)


def angular_bound(T, B, fixed_field):
    if not fixed_field:
        return B**2
    rho = Y*T/MU
    diff = atan(rho)-atan(rho*np.sinc(B/pi)) + B**2*MU*T*(log(2.)-.5)/3
    return B**2+(2*sqrt(exact(T))+diff)*diff


def compute():
    data = {'mu':MU, 'peak':Y, 'LCFA':exp(-pi*MU**2/Y), 'rows':[]}
    for T, fixed_field in [(T, f) for T in (8.,20.,40.) for f in (True,False)]:
        base = exact(T)
        frame, n1 = scattering(T, 5e-13, True, fixed_field)
        lab, n2 = scattering(T, 5e-13, False, fixed_field)
        loose, _ = scattering(T, 4e-10, True, fixed_field)
        agreement = np.max(abs(lab-frame))
        error = np.max(abs(frame[:,0]-base))
        repeat = np.max(abs(loose-frame))
        tail = 2*(1.5*Y*T*T*log1p(exp(-2*C)) + exp(-2*C))
        require(max(n1,n2)<3e-10 and agreement<5e-11 and error<5e-11 and
                repeat<1e-7 and tail<2e-12, ('checks',T,n1,n2,agreement,error,repeat,tail))
        rows = []
        for i,B in enumerate(ANGLES):
            a,b = frame[:,i]
            mean = (a+b)/2
            bound = angular_bound(T,B,fixed_field)
            require(abs(mean-base)<=bound+5e-11, ('angular estimate',T,B))
            if B == .001:
                require(bound/base<.00032, 'small angle')
            rows.append(dict(B=B, plus=a, minus=b, mean=mean,
                             relative=mean/base-1, absolute_limit=bound))
        data['rows'].append(dict(T=T, fixed_field=fixed_field, straight=base, tail=tail, norm=max(n1,n2),
                                 frame_error=agreement, straight_error=error,
                                 tolerance_change=repeat, angles=rows))
    return data


if __name__=='__main__':
    data = compute()
    file = ROOT/'rotation.json'
    if sys.argv[1:] == ['--write']:
        file.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    def compare(x,y):
        if isinstance(x,dict):
            require(x.keys()==y.keys(),'keys')
            for k in x: compare(x[k],y[k])
        elif isinstance(x,list):
            require(len(x)==len(y),'size')
            for a,b in zip(x,y): compare(a,b)
        else:
            require(abs(x-y)<2e-8,(x,y))
    compare(data,json.loads(file.read_text()))
    for row in data['rows']:
        print(row['T'],row['fixed_field'],row['straight'],row['angles'][-1]['mean'])
