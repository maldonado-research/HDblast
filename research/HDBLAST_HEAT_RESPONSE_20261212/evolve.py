"""Post-pulse evolution. All times are measured from the common receiver cut."""
import json
from math import exp, log, sqrt
from pathlib import Path
import runpy
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
old = runpy.run_path(str(HERE.parent/'HDBLAST_RETURN_FEEDBACK_20261212/post/check.py'))
screen = runpy.run_path(str(HERE/'scales.py'))['screen']


def minimum(k,mu,W,r):
    """Minimum of the heat-aware test for future inverse squared radii d >= k."""
    B = r/(k*k)
    def derivative(d):
        return 2*d*(mu + 2*B*(1+W+B*d*d))-1
    d = k if derivative(k)>=0 else brentq(derivative,k,1/mu,xtol=1e-16)
    value = W+B*d*d
    return mu*d*d + value*(2+value) - d, d


def evolve(tail, rate, fine=True, keep_mass=False, end=5000., trace=None):
    """Integrate in receiver proper time. Change to the expanding root at a=12."""
    a, H, phi, u, x, r, mu = (tail[k] for k in ('a','H','phi','u','x','r','mu'))
    if not (tail['status']=='closed' and tail['final_power'] < 1e-18 and
            a*a>2*mu>0 and H<0 and r>0 and u>0 and 0<phi<old['D']):
        raise ValueError('Review cut')
    C = old['matter'](phi,u,r+.5*x*x)[2]
    shift = a**4*(H*H+1/a**2-C*(2+C))-mu
    if abs(shift)>5e-5:
        raise ArithmeticError('Pulse constraint')
    if keep_mass:
        H = -sqrt(C*(2+C)+mu/a**4-1/a**2)
    else:
        mu += shift
    g = 0. if rate is None else sqrt(rate)
    # n, field, speed, stored amplitude, radiation, log gap mass, then early checks
    z = np.array([log(a),phi,u,x,r,log(mu),H,0.,0.,0.,0.,0.,0.,0.])
    early = True
    err = dict(junction=0., work=0., mass=0., margin=0., heat=0.)
    events = {}
    min_ext = 1.
    start_margin = 1/(4*mu)-C*(2+C)

    def state(y):
        n,phi,u,x,r,lm = y[:6]
        m, k = exp(lm-4*n), exp(-2*n)
        V, slope, e, p, L, b2 = old['matter'](phi,u,r+.5*x*x)
        h = y[6] if early else sqrt(e*(2+e)+m-k)
        w = 3*u*u+2*x*x+4*r
        acc = e*(2+e)-m-(1+e)*w-L
        return m,k,V,slope,e,p,L,b2,h,w,acc

    def rhs(t,y):
        n,phi,u,x,r,lm = y[:6]
        m,k,V,slope,e,p,L,b2,h,w,acc = state(y)
        drag, heat, dx = (u,u*u,0.) if rate is None else (g*x, rate*x*x, g*u-(rate+2*h)*x)
        zm = 1+e-h
        dy = [h,u,-slope-(3*h+b2)*u-drag,dx,heat-4*h*r,2*zm*L/m]
        if early:
            # Friedmann acceleration, pressure work, bulk loss, mass gain,
            # compression by scalar and radiation-like matter, leakage and heat.
            dy.extend([acc-h*h,3*exp(3*n)*h*p,exp(3*n)*L,2*exp(4*n)*zm*L,
                       -6*(1+e)*h*u*u,-2*(1+e)*h*(2*x*x+4*r),
                       2*L*(exp(4*n-2*lm)*zm/4-1-e),exp(4*n)*heat])
        return dy

    def snapshot(t,y):
        n,phi,u,x,r,lm = y[:6]
        m,k,V,slope,e,p,L,b2,h,w,acc = state(y)
        out = dict(t=t,a=exp(n),loga=n,H=h,phi=phi,u=u,x=x,r=r,m=m,mu=exp(lm),
                   acceleration=acc,density=e,V=V,share=r/e,margin=.25*exp(-lm)-e*(2+e),
                   geometric=1-2*exp(lm-2*n),L=L)
        if early:
            out['floor'], out['minimizer'] = minimum(k,exp(lm),e-r,r)
            out.update(scalar_cost=y[10],fluid_cost=y[11],leak_cost=y[12])
        return out

    def margin(t,y):
        e = state(y)[4]
        return .25*exp(-y[5])-e*(2+e)

    def floor(t,y):
        k,e = state(y)[1],state(y)[4]
        return minimum(k,exp(y[5]),e-y[4],y[4])[0]

    def wide(t,y): return y[0]-log(12.)
    def turn(t,y): return y[6]
    def lock(t,y): return 1-2*exp(y[5]-2*y[0])
    def crest(t,y): return y[1]-old['D']
    def gate(t,y): return y[1]-old['D']-old['WIDTH']
    def reverse(t,y): return y[2]
    def stop(t,y): return y[6]
    def exterior(t,y): return 1+exp(-2*y[0])-exp(y[5]-4*y[0])
    for event in (turn,lock,crest,gate,reverse,stop,exterior,wide):
        event.terminal = True
        event.direction = 1 if event in (turn,crest,gate,wide) else -1
    floor.direction = 1
    margin.direction = -1
    events['cut'] = snapshot(0.,z)
    t = 0.

    def advance(until,step,targets):
        nonlocal z,t,min_ext
        sol = solve_ivp(rhs,(t,until),z,events=targets+(exterior,),method='DOP853',
                        rtol=2e-12 if fine else 2e-10, atol=2e-16 if fine else 1e-14,
                        max_step=step if fine else 2*step)
        if not sol.success or len(sol.t_events[-1]):
            raise ArithmeticError(('Exterior or integration failure',sol.message))
        for f,ts,ys in zip(targets,sol.t_events,sol.y_events):
            if len(ts):
                if f.__name__ in events or len(ts)>1:
                    raise ArithmeticError(f.__name__)
                events[f.__name__] = snapshot(ts[0],ys[0])
        for ti,y in zip(sol.t,sol.y.T):
            n,field,v,b,rad,lm = y[:6]
            m,k,V,slope,e,p,L,b2,h,w,acc = state(y)
            if trace is not None:
                trace.append(snapshot(ti,y))
            min_ext = min(min_ext,1+k-m)
            if rad<0 or m<=0 or e<=0 or field<=0:
                raise ArithmeticError('Check positivity')
            if early:
                err['junction'] = max(err['junction'],abs(h*h+k-e*(2+e)-m))
                err['work'] = max(err['work'],abs(exp(3*n)*e-a**3*C+y[7]+y[8]))
                err['mass'] = max(err['mass'],abs(exp(lm)-mu-y[9]))
                err['margin'] = max(err['margin'],abs(margin(ti,y)-start_margin+sum(y[10:13])))
                err['heat'] = max(err['heat'],abs(exp(4*n)*rad-a**4*r-y[13]))
        z,t = sol.y[:,-1],sol.t[-1]

    advance(.1,.0002,(crest,reverse,floor,margin,lock,turn))
    if 'crest' not in events:
        raise ArithmeticError('Review first climb')
    advance(.2,.00008,(gate,reverse,floor,margin,lock,turn))
    if 'gate' not in events:
        raise ArithmeticError('Review shoulder')
    advance(100.,.04,(turn,floor,margin,lock))
    if 'turn' in events:
        if 'margin' in events or 'floor' in events or events['turn']['acceleration']<=0:
            raise ArithmeticError('Review turn')
        advance(200.,.06,(wide,stop))
        if 'stop' in events:
            if events['stop']['acceleration']>=0:
                raise ArithmeticError('Check maximum')
            # Begin strictly after the maximum to distinguish tangencies.
            advance(t+.1,.002,(turn,margin,lock))
            if z[6]>=0 or lock(t,z)<=0 or margin(t,z)<=0:
                raise ArithmeticError('Check recollapse')
            if floor(t,z)>0:
                events['positive'] = snapshot(t,z)
                advance(300.,.04,(turn,margin,lock))
            else:
                advance(300.,.04,(turn,floor,margin,lock))
    if 'lock' in events:
        if 'margin' not in events or not (events['lock']['H']<0 and events['lock']['margin']<0):
            raise ArithmeticError('Check lock')
        first = events.get('floor', events.get('positive'))
        if not (first['t']<=events['margin']['t']<t and events['lock']['floor']>0):
            raise ArithmeticError('Check order of tests')
        outcome = 'recollapsed' if 'turn' in events else 'locked'
    elif 'wide' in events and z[6]>0:
        events['early'] = snapshot(t,z)
        early = False
        z = z[:6]
        advance(end,1.,())
        last = events['late'] = snapshot(t,z)
        for tag,rho in [('radiation',last['r']),('store',last['r']+.5*last['x']**2),
                        ('material',last['density'])]:
            last[tag] = screen(last['a'],float(rho))
        outcome = 'expanded'
    else:
        raise ArithmeticError(('Review turn',events))
    if min_ext<=0 or max(err.values())>1e-7:
        raise ArithmeticError((min_ext,err))
    return dict(outcome=outcome,events=events,errors=err,min_exterior=min_ext,mu_correction=shift)


if __name__=='__main__':
    data=json.loads(Path(sys.argv[1]).read_text())
    result=evolve(data['tail'],data['rate'])
    print(json.dumps(result,indent=2,allow_nan=False))
