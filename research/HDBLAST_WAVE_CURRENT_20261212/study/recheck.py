"""Receiver replay with independent momentum coordinates and the saved incident pulse."""
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
REF = HERE.parent / 'base/research/HDBLAST_GAUGE_HEATING_20261212/results.json'
M, L, D = 2.435e18, 50.e-6/1.973269804e-16, 16*pi**2/30
fL = sqrt(1e-5*((6/D)**.25*sqrt(M*L))**3/1000)
B, n = .05*sqrt(6)*M*L/(2*pi*fL), 3


def replay(mix, fine):
    with np.load(HERE / f'drive_{mix}.npz', allow_pickle=False) as data:
        t, j = data['t'], data['j']
        a0, h0, mu0 = (float(data[k]) for k in ('a0', 'H0', 'mu0'))
        ref = {k: float(data[k]) for k in ('t_gate','t_stop','phi_stop','r_stop','H_stop')}
    if t[0] != 0 or not (0 < ref['t_gate'] < ref['t_stop'] <= t[-1]):
        raise ValueError('Invalid time range')
    pulse = CubicSpline(t, j, extrapolate=False)
    cold = json.loads(REF.read_text())['runs'][f'16384-{mix}-main']['cut']
    target = 1e-4 * cold['u']**2 / 2
    s = a0**2 * 1e-30
    # x=X/s and y=Y/(s*c) keep the growing quadrature well scaled.
    c = sqrt(B/n)
    start = [a0,h0,mu0,0.,0.,1.,0.,0.,1/c,0.,0.]

    def unpack(z):
        a,h,mu,phi,P,x1,x2,y1,y2,W,I = z
        x2sum = x1*x1 + x2*x2
        u = (P - B*s*s*(x2sum-1)/(2*n))/a**3
        r = .5*s*s*(x2sum+c*c*(y1*y1+y2*y2))/a**4
        w = phi/.0012
        v = .01272*w*w*(3-2*w)
        return u, r, v + u*u/2 + r, -v + u*u/2 + r/3

    def rhs(time,z):
        a,h,mu,phi,P,x1,x2,y1,y2,W,I = z
        u,r,e,p = unpack(z)
        w = phi/.0012
        slope = 6*.01272/.0012 * w*(1-w)
        b = 95/((1.e12*phi*phi+.01)**.1*(1+(1.e6*phi/69)**2))
        incident = float(pulse(time))
        F, R = incident**2, (incident-b*u)**2
        return [a*h, a**-2-2*mu/a**4-(1+e)*(3*u*u+4*r)-F-R,
                2*a**4*((1+e-h)*R-(1+e+h)*F), u,
                a**3*(b*(2*incident-b*u)-slope),
                n*c*y1/a, n*c*y2/a, (B*u-n/a)*x1/c, (B*u-n/a)*x2/c,
                a**3*(F-R-3*h*p), B*u*s*s*c*(x1*y1+x2*y2)]

    def stop(time,z): return unpack(z)[0]
    def gate(time,z): return unpack(z)[1] - s*s/z[0]**4 - target
    stop.direction, stop.terminal, gate.direction = -1, True, 1
    tol = 5e-13 if fine else 1.e-11
    sol = solve_ivp(rhs,(0.,t[-1]),start,method='DOP853',events=(gate,stop),
                    rtol=tol,max_step=1.e-6 if fine else 4.e-6,
                    atol=tol*np.array([1,.00001,1,.000001,.001,1,1e-6,1,1e-6,1e-7,1e-60]))
    if not (sol.success and np.isfinite(sol.y).all() and
            all(len(event)==1 for event in sol.t_events) and
            0 < sol.t_events[0][0] < sol.t_events[1][0] and
            min(sol.y[3])>=0 and max(sol.y[3])<.0012 and max(sol.y[1])<0):
        raise ArithmeticError((sol.message,sol.t_events))
    a,h,mu,phi = sol.y[:4]
    u,r,e,p = unpack(sol.y)
    if min(u[1:-1])<=0 or min(1+1/a**2-mu/a**4)<=0:
        raise ArithmeticError('Invalid first climb')
    errors = dict(junction=max(abs(a**4*(h*h+a**-2-e*(2+e))-mu)),
                  energy=max(abs(a**3*e-s*s/a0-sol.y[9])),
                  wave=max(abs(a**4*r-s*s-sol.y[10])))
    obs = dict(t_gate=sol.t_events[0][0],t_stop=sol.t[-1],phi_stop=phi[-1],
               r_stop=r[-1],H_stop=h[-1])
    diff = {k:abs(obs[k]-ref[k]) for k in obs}
    return dict(events=obs, differences=diff, residuals=errors)


def check(mix):
    coarse,fine = (replay(mix, fine) for fine in (False,True))
    sensitivity = {k:abs(coarse['events'][k]-v) for k,v in fine['events'].items()}
    fine.update(mix=mix, sensitivity=sensitivity)
    if (max(fine['differences'].values()) > 1e-7 or
            max(fine['residuals'].values()) > 1e-9 or
            max(sensitivity.values()) > 1e-9):
        raise ArithmeticError(fine)
    return fine


if __name__ == '__main__':
    print(json.dumps([check(mix) for mix in (0,1)], indent=2, allow_nan=False))
