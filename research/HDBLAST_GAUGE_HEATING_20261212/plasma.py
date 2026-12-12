"""Post-pulse shell with a kinetic debit and a thermal gauge bath. See model.md."""
from math import asinh, exp, log, pi, sqrt, tanh
from pathlib import Path
from runpy import run_path

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent/'HDBLAST_RETURN_FEEDBACK_20261212/post/check.py'))
matter = OLD['matter']
S = run_path(str(HERE.parent/'HDBLAST_HEAT_RESPONSE_20261212/scales.py'))
M, L, QMIN = S['M4_GEV'], S['L_MAX'], S['Q_MIN']
D, KAPPA = pi*pi*16/30, 1e-5
C = (6/D)**.25*sqrt(M*L)
GRID = [(d, k) for d in (1e-6, 1e-4, .01) for k in
        (0,100,450,500,550,600,625,650,675,700,1000,3000,10000)]
GRID += [(.01,100000), (0.,0)]


def evolve(tail, delta, K, keep_mu=False, fine=False):
    """Use rapidity and a fourth root of density. Zero seed selects the cold branch."""
    a, H, mu, phi, u = [tail[k] for k in ('a','H','mu','phi','u')]
    if not (0 <= delta < 1 and K >= 0 and 0 < phi < OLD['D'] and u>0 and
            H<0 and 0<2*mu<a*a and tail['r']==tail['x']==0):
        raise ValueError('Invalid input')
    e = matter(phi,u,0)[2]
    shift = a**4*(H*H+a**-2-e*(2+e))-mu
    if abs(shift) > 4e-5:
        raise ArithmeticError('Transport error')
    if keep_mu:
        H = -sqrt(e*(2+e)+mu/a**4-a**-2)
    else:
        mu += shift
    w, u = (delta*u*u/2)**.25, sqrt(1-delta)*u
    if abs(matter(phi,u,w**4)[2]-e)>1e-16:
        raise ArithmeticError('Seed debit')
    y = np.array([asinh(a*H),phi,u,w,log(a),log(mu)])
    k = K if delta else 0
    bias = sqrt(D*k/(KAPPA*C))
    inv_fL = sqrt(k/(KAPPA*C**3))

    def rhs(t,y):
        th,phi,u,w,n,lm = y
        V,slope,e,p,lost,b2 = matter(phi,u,w**4)
        m = exp(lm-4*n)
        P = sqrt(e*(2+e)+m)
        H = tanh(th)*P
        return [(e*(2+e)-m-(1+e)*(3*u*u+4*w**4)-lost)/P,
                u, -slope-(3*H+b2+k*w**3)*u, k*u*u/4-H*w,
                H, 2*(1+e-H)*lost/m]

    def crest(t,z): return z[1]-OLD['D']
    def shoulder(t,z): return z[1]-OLD['D']-OLD['WIDTH']
    def reverse(t,z): return z[2]
    def lock(t,z): return 2*z[4]-z[5]-log(2)
    def turn(t,z): return z[0]
    def stop(t,z): return z[0]
    for fn in (crest, shoulder, reverse, lock, turn, stop):
        fn.terminal = True
        fn.direction = 1 if fn in (crest, shoulder, turn) else -1
    events = {}
    samples = []
    t = 0.
    for goal, targets, step in (
            ('crest',(crest,reverse,lock,turn),.00015),
            ('shoulder',(shoulder,reverse,lock,turn),.00015),
            ('turn',(turn,lock),.3), ('end',(stop,),4.)):
        sol = solve_ivp(rhs, (t,5000.), y, method='DOP853',
                        rtol=1e-12 if fine else 2e-11, atol=2e-16 if fine else 2e-15,
                        max_step=step/2 if fine else step, events=targets)
        if not sol.success or not np.isfinite(sol.y).all():
            raise ArithmeticError(sol.message)
        samples.append(sol.y)
        t, y = float(sol.t[-1]),sol.y[:,-1]
        hit = next((fn.__name__ for fn,ts in zip(targets,sol.t_events) if len(ts)),'end')
        events[hit]=t
        if hit!=goal:
            if hit not in ('lock','reverse','stop'):
                raise ArithmeticError(('Unexpected sequence', events))
            break
    th,phi,u,w,n,lm = np.hstack(samples)
    E = np.array([matter(p,v,q**4)[2] for p,v,q in zip(phi,u,w)])
    m = np.exp(lm-4*n)
    P = np.sqrt(E*(2+E)+m)
    err = np.max(abs(n+np.log(P)-np.logaddexp(th,-th)+log(2)))
    ext = 1+np.exp(-2*n)-m
    if (min(ext)<=0 or min(w)<0 or (delta and min(w)<=0) or err>1e-7
            or ('turn' in events and hit=='end' and th[-1]<=0)):
        raise ArithmeticError((min(ext),min(w),err))
    logQ = n[-1]+log(w[-1]) if delta else None
    ratio = w[-1]**4/E[-1]
    ok = bool(hit=='end' and 'turn' in events and ratio>=.99 and logQ>=log(QMIN))
    return dict(delta=delta,K=K,events=events,outcome=hit,screen=ok,
                shift=shift,logQ=logQ,loga=n[-1],H=P[-1]*tanh(th[-1]),
                share=ratio,bulk_ratio=m[-1]/(E[-1]*(2+E[-1])),
                junction=err,exterior=min(ext),T_end=C*w[-1]/L,
                T_visible=S['C_T']*sqrt(M/L)*w[-1],T_max=C*max(w)/L,
                max_bias=max(bias*abs(u)/w) if delta else 0.,
                max_T_over_f=C*max(w)*inv_fL,cut_r=w[0]**4,
                end_r=w[-1]**4,crest_r=samples[0][3,-1]**4 if 'crest' in events else None)
