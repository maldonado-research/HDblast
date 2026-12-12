"""Collisionless return with no further creation. The canonical labels remain fixed."""
import json
from pathlib import Path
from functools import lru_cache
from math import pi
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import erfcx, roots_laguerre
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
EPS = 2e-25


def check(ok, where):
    if not ok:
        raise ArithmeticError(where)


def potential(phi):
    f = phi/.0012
    return .01272*f*f*(3-2*f)


class Sweep:
    def __init__(self, pulse):
        ref = json.loads((HERE/f'zero{pulse}.json').read_text())
        self.r = ref
        self.a0, self.B = ref['a0'], ref['B']
        self.rate, self.mu = ref['rate'], ref['mu']
        self.c = 3/(self.a0*self.rate)
        self.A0, self.x0 = ref['potential'], ref['x']
        doc = json.loads((HERE/'base/input.json').read_text())
        inc = np.array(doc['inputs'][f'{pulse}-16384']['incident'])
        self.t, self.j = inc.T.copy()
        self.end = (self.t[-1]-ref['t'])*self.rate
        u, y, w = np.load(HERE/f'birth{pulse}.npy', allow_pickle=False).T.copy()
        check(np.all(y > 0) and np.all(w > 0), 'charge weights')
        check(abs(.5*w.sum()-ref['pairs'])<1e-18, 'pairs')
        check(np.all(np.diff(u) > 0) and u[-1] < self.A0, 'canonical labels')
        check(ref['x2'] == ref['y2'] == 0, 'one magnetic seed')
        check(self.t[0] < ref['t'] < self.t[-1], 'incident interval')
        self.u, self.w, self.transverse = u, w, y/pi
        self.rty = np.sqrt(pi/y)
        self.energy = w*np.sqrt(y)/2
        self.inverse = w*pi/np.sqrt(y)
        a, h, phi, speed = (ref[k] for k in ['a', 'H', 'phi', 'u'])
        self.D0 = self.moments(self.A0, a/self.a0)[0]
        self.W0 = self.x0**2/2
        e = potential(phi)+.5*speed**2+EPS*(self.D0+self.W0)/(a/self.a0)**4
        mg = a**4*(h*h+1/a**2-e*(2+e))
        self.initial = np.array([a, h, phi, speed, mg, self.A0, 0., 0., 0., 0., 0.])
        check(abs(self.D0-ref['D']) < 1e-15, 'start energy')
        check(abs(self.moments(self.A0, a/self.a0)[1]-ref['J']) < 1e-17, 'start current')

    @lru_cache(maxsize=1)
    def moments(self, A, alpha, all_moments=False):
        d = A-self.u
        r = np.sqrt((alpha*self.mu)**2+d*d)
        s = erfcx(r*self.rty)
        m = self.inverse*s
        J = d@m
        M = self.mu**2*alpha*m.sum()
        D = self.w@r+self.energy@s
        if not all_moments:
            return D, J, M
        PL = (d*d)@m
        PT = .5*((self.w*r+self.energy*s)-r*r*m).sum()
        return D, J, M, PL, PT

    def quadrature(self, A, alpha):
        # Direct positive pressure integrals, checked only at reported events.
        d = A-self.u
        nodes, weights = roots_laguerre(24)
        total = np.zeros(5)
        for node, weight in zip(nodes, weights, strict=True):
            l2 = self.transverse*node
            omega = np.sqrt((self.mu*alpha)**2+d*d+l2)
            v = self.w/omega
            total += weight*np.array([self.w@omega, v@d, self.mu**2*alpha*v.sum(),
                                      v@(d*d), .5*(v@l2)])
        return total

    def rhs(self, s, vec):
        a, h, phi, speed, mg, A, y = vec[:7]
        x = self.x0+self.c*(A-self.A0)
        alpha = a/self.a0
        D, J, M = self.moments(A, alpha)
        density = EPS*(.5*(x*x+y*y)+D)/alpha**4
        trace = EPS*alpha*M/alpha**4
        e = potential(phi)+.5*speed**2+density
        j = np.interp(self.r['t']+s/self.rate, self.t, self.j)
        v = 1e6*phi
        b = 95*(v*v+.01)**(-.1)/(1+(v/69)**2)
        F, R = j*j, (j-b*speed)**2
        f = phi/.0012
        Vp = 6*.01272/.0012*f*(1-f)
        G = self.B*x*y
        Hdot = (1/a**2-2*mg/a**4-(1+e)*(3*speed**2+4*density-trace)-F-R)
        udot = 2*b*j-(b*b+3*h)*speed-Vp-EPS*G/alpha**4
        mdot = -2*a**4*((1+e+h)*F-(1+e-h)*R)
        return np.array([a*h/self.rate, Hdot/self.rate, speed/self.rate, udot/self.rate,
                         mdot/self.rate, y/alpha, (self.B*speed-3/a)*x/self.rate-J/alpha,
                         speed*G/self.rate, y*J/alpha, alpha*h*M/self.rate,
                         -G/(self.rate*alpha**4)])

    def observe(self, s, vec):
        a, h, phi, speed, mg, A, y, roll, work, compression, impulse = vec
        x = self.x0+self.c*(A-self.A0)
        alpha = a/self.a0
        D, J, M, PL, PT = self.moments(A, alpha, True)
        wave = (x*x+y*y)/2
        e = potential(phi)+.5*speed**2+EPS*(wave+D)/alpha**4
        return dict(ds=s,elapsed_seconds=s/self.rate*50e-6/299792458,
                    t=self.r['t']+s/self.rate,a=a,H=h,phi=phi,u=speed,mass=mg,
                    potential=A,x=x,y=y,electric=y/alpha**2,J=J,D=D,wave=wave,PL=PL,PT=PT,
                    mass_trace=alpha*M,anisotropy=(PL-PT)/D,roll=roll,work=work,
                    compression=compression,du_over_eps=impulse,
                    returned=-work/self.D0,scalar=-roll/self.D0,
                    budget=wave+D-self.D0-self.W0-roll-compression,
                    ledger=D-self.D0-work-compression,
                    junction=h*h+1/a**2-e*(2+e)-mg/a**4,
                    trace=D-PL-2*PT-alpha*M)

    def simulate(self, step=500., tolerance=1e-8):
        def field(s,z):
            return z[6]
        def slope(s,z):
            return self.rhs(s,z)[6]-2*z[1]*z[6]/self.rate
        def zero(s,z):
            return self.moments(z[5],z[0]/self.a0)[1]
        def half(s,z):
            return z[8]+self.D0/2
        field.terminal = True
        field.direction = 1
        slope.direction = 1
        zero.direction = half.direction = -1
        sol = solve_ivp(self.rhs, [0., min(self.end,240000.)], self.initial, method='DOP853',
                        max_step=step, dense_output=True, events=[field,slope,zero,half],
                        rtol=tolerance, atol=tolerance*np.array(
                            [1.,.001,.0001,.01,1.,1.,.001,1e-6,1e-6,1e-13,1e-5]))
        check(sol.success,'time integration')
        return sol


def run(model, h, tol):
    sol = model.simulate(h,tol)
    check(all(len(v)==1 for v in sol.t_events),'event count')
    end, trough, zero, half = [v[0] for v in sol.t_events]
    check(0 < half < trough < zero < end, 'event order')
    events = dict(start=0.,half=half,trough=trough,current_zero=zero,end=end)
    rows = {k:model.observe(s,sol.sol(s)) for k,s in events.items()}
    check(abs(rows['end']['y']) < 1e-12 and rows['end']['J'] < 0, 'second zero')
    check(rows['trough']['electric'] < 0 and rows['trough']['J'] > 0, 'trough')
    alpha = rows['current_zero']['a']/model.a0
    root = brentq(lambda A:model.moments(A,alpha)[1],model.u[0],model.u[-1])
    check(abs(root-rows['current_zero']['potential'])<1e-9,'current zero')
    for row in rows.values():
        A, a = row['potential'], row['a']/model.a0
        v = model.quadrature(A,a)
        np.testing.assert_allclose(model.moments(A,a,True),v,rtol=2e-7,atol=2e-19)
    sample = [model.observe(s,sol.sol(s)) for s in np.linspace(0,end,513)]
    check(all(r['H']<0 and r['u']>0 and r['x']>0 and r['anisotropy']>.99992
              for r in sample), 'sampled branch')
    check(all(r['y']<0 for r in sample[1:-1]), 'sampled field')
    check(all((zero-r['ds'])*r['J']>=0 for r in sample), 'sampled current')
    worst = {k:max(abs(r[k]) for r in sample+list(rows.values()))
             for k in ['budget','ledger','junction','trace']}
    check(max(worst['budget'],worst['ledger'])<max(1e-11,.15*tol), 'energy residuals')
    check(worst['junction']<1e-12 and worst['trace']<1e-17,'geometry and trace')
    # Compare the integrated current work with a static prediction at the
    # initial radius. The error bound assumes nonincreasing alpha.
    a_start = model.initial[0]/model.a0
    A_star = brentq(lambda A:model.moments(A,a_start)[1],model.u[0],model.u[-1])
    D_star = model.moments(A_star,a_start)[0]
    estimate = 1-D_star/model.D0
    span = model.u[-1]-model.u[0]
    current = rows['current_zero']
    check(abs(root-A_star) <= span*np.log(a_start/alpha),'current zero drift')
    delta = a_start-rows['end']['a']/model.a0
    check(0 < delta < 2.5e-6,'radius excursion')
    error = model.mu*model.w.sum()*2.5e-6/model.D0
    residual = abs(estimate-current['returned'])
    check(residual <= error+worst['ledger']/model.D0,'return interval')
    check(max(r['returned'] for r in sample) <= estimate+error+worst['ledger']/model.D0,
          'sampled return ceiling')
    rows['diagnostics'] = dict(step=h,rtol=tol,root=root,worst=worst,
                               initial_root=A_star,initial_min_D=D_star,prediction=estimate,
                               conditional_width=error,observed_delta_alpha=delta,
                               work_difference=residual)
    return rows


def compute():
    output = {}
    for p in [0,1]:
        model = Sweep(p)
        rows = output[str(p)] = {}
        for tag,h,tol in [('coarse',600.,1e-8),('fine',120.,2e-11)]:
            run_rows = rows[tag] = run(model,h,tol)
            print(p,tag,run_rows['trough']['electric'],run_rows['current_zero']['returned'],
                  run_rows['end']['ds'],run_rows['end']['returned'],flush=True)
    return output


def compare(rows,reference):
    check(rows.keys()==reference.keys(),'archived fields')
    for event in rows:
        if event == 'diagnostics':
            continue
        for k,v in rows[event].items():
            if k in {'budget','ledger','junction','trace'}:
                continue
            np.testing.assert_allclose(v,reference[event][k],rtol=5e-6,atol=1e-13,
                                       err_msg=f'{event} {k}')


if __name__=='__main__':
    path = HERE/'legacy.json'
    output = compute()
    for p,runs in output.items():
        compare(runs['coarse'],runs['fine'])
    if '--write' in sys.argv:
        path.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')
    stored = json.loads(path.read_text())
    for p,runs in output.items():
        for tag,run_rows in runs.items():
            compare(run_rows,stored[p][tag])
