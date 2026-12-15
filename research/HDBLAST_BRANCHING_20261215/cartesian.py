"""Independent DOP853 replay. Run python3 -I -B cartesian.py with NumPy and SciPy."""
import csv
from dataclasses import dataclass
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
POWER = HERE.parent / 'HDBLAST_SCALAR_POWER_20261214'
BATH = HERE.parent / 'HDBLAST_THERMAL_BATH_20261215'
M, D = .02, .01
NU = (4/7)*10.75*(10.75/106.75)**(1/3)
ODE = dict(method='DOP853', rtol=2e-12, atol=2e-20)
TOL, BUDGET_TOL = 1e-8, 2e-7


def read(path):
    with path.open(newline='') as f:
        return [{k: v if k in ('case', 'profile') or not v else float(v)
                 for k, v in row.items()} for row in csv.DictReader(f)]


def key(r):
    return (r['case'], r.get('stretch', 1), r.get('drag', r.get('g')),
            round(r.get('q0', r.get('q_initial', 1/3)), 10))


def G(t):
    return t/(1+2*t)**1.5


@dataclass(frozen=True)
class Exit:
    Z: float
    U: float
    W: float
    E: float
    K: float
    t: float
    Q: float
    X: float
    drag: float
    temp: float

    def initial(self):
        # Cartesian field, velocity, scale factor, visible and hidden radiation,
        # total comoving energy from its trace, three weighted radiation integrals.
        return [self.Z, self.U, 1., 0., self.W, self.E+self.W, 0., 0., 0.]


def reconstruct(r, shell):
    # Invert the sudden-conversion curvature K, independently of delayed.csv.
    # Radius in Mpc, L in metres, temperatures and reduced Planck mass in GeV.
    radius = 299792458/70000/sqrt(r['K'])
    a_end = shell['a']*exp(r['N_end'])
    scaled_temp = 2.72548*8.617333262e-14*(radius*3.0856775814913673e22/a_end)
    theta = scaled_temp*((43/11)/106.75)**(1/3)/sqrt(1.973269804e-16*2.435e18*r['L_m'])
    E = 106.75*pi**2*theta**4/(90*M*M)
    W = E*r['beta_end']/(1-r['beta_end'])
    U = sqrt((E-W)/3)
    Z = sqrt(2*U*U+W)
    z0 = sqrt(.02544)-M*(shell['p']-.0012*r['stretch']-.000015)
    h0 = sqrt(z0*z0+shell['u']**2+2*shell['fluid'])
    t = r['t_end']
    Q = r['g']/(3*h0)*sqrt(.5*M*M*W/shell['fluid'])*G(t)/G(r.get('q_initial', 1/3)**2)
    X = sqrt(1.5*Q/W)*U
    y = 3*t/(1+2*t)
    drag = 3*Q*sqrt(E+W)*(X-y)/((1-y)*X)
    mass = M*1.973269804e-16/r['L_m']
    rho = 3*W*(2.435e18/mass)**2  # rho_hidden / mass^4
    temp = (1-t)*(rho/(1.5*pi**4*1000*(1+2*t)))**.25
    return Exit(Z, U, W, E, r['K'], t, Q, X, drag, temp)


def integrate(rhs, span, state, **options):
    sol = solve_ivp(rhs, span, state, **ODE, **options)
    if not sol.success:
        raise ValueError(sol.message)
    return sol


def charged(e, width):
    # c = a^3 n/n_e. Recover t from charge and energy, without evolving log t.
    def invert(w, c):
        target = G(e.t)*c*c*(e.W/w)**1.5
        return brentq(lambda t: G(t)-target, 0, 1, xtol=1e-15)

    def rhs(_, state):
        z, u, a, v, w, trace, c, log_s = state
        H = sqrt(z*z+u*u+(w+v)/a**4)
        b = min(1., max(0., (1-z/e.Z)/width))
        S = (1-b)**2*(1+2*b)
        t = invert(w, c)
        X = e.X*(u/e.U)*(e.W/w)*a*c
        Y = 3*t/(1+2*t)
        j = (X-Y)/(1-Y)
        force = H*sqrt(6*e.Q*e.W)*c/a**3*S*j
        return [-u, z-(3*H+D*(1-S))*u-force, H*a, 2*D*(1-S)*u*u*a**4,
                2*force*u*a**4, H*a**4*(4*z*z-2*u*u), 3*H*S*j*c, 3*H*S*j*j]

    def end(_, state):
        return state[0]-e.Z*(1-width)

    end.terminal = True
    initial = e.initial()[:6]+[1., 0.]
    sol = integrate(rhs, (0, 1), initial, events=end, max_step=width/12)
    if sol.status != 1:
        raise ValueError('Missing charged switch')
    z, u, a, v, w, trace, c, log_s = sol.y[:, -1]
    t = invert(w, c)
    if abs(.75*log((w/e.W)*(1+2*e.t)/(1+2*t))-log_s) > 1e-10:
        raise ValueError('Hidden entropy identity')
    fields = dict(sigma_off=sol.t[-1], t_final=t, charge_ratio=c, entropy_ratio=exp(log_s),
                  visible_at_off=v/e.E, excursion_M=sqrt(6)*(e.Z-z), T_duration=e.temp*sol.t[-1])
    return [z, u, a, v, w, trace, 0., 0., 0.], fields


def batch(jobs, exits, initial, start, stop, dense=False):
    # Advance independent histories on one adaptive grid. Charged jobs enter
    # here only after their mobility has fallen to zero.
    ze = np.array([exits[k].Z for k, _, _ in jobs])
    de = np.array([exits[k].drag for k, _, _ in jobs])
    rates = np.array([1/p if mode == 'exp' else 0 for _, mode, p in jobs])
    powers = np.array([int(2*p) if mode == 'pow' else 0 for _, mode, p in jobs])
    active = (rates+powers) > 0

    def rhs(sigma, y):
        z, u, a, v, w = y.reshape(9, -1)[:5]
        H = np.sqrt(z*z+u*u+(v+w)/a**4)
        S = active*np.exp(-sigma*rates)*(z/ze)**powers
        dh, dv = de*S, D*(1-S)
        source = 2*(a*a*u)**2
        return np.concatenate((-u, z-(3*H+dh+dv)*u, H*a, dv*source, dh*source,
                               H*a**4*(4*z*z-2*u*u),
                               *(D*source*exp(-sigma/p) for p in (1, 3, 10))))

    return integrate(rhs, (start, stop), np.asarray(initial).T.ravel(),
                     dense_output=dense, t_eval=[stop])


def weights(e, i, v, early):
    def state(t):
        return early.sol(t).reshape(9, -1)[:, i]

    tz = brentq(lambda t: state(t)[0], 0, 2.75)
    tu = brentq(lambda t: state(t)[1], tz, 4.5)

    # Solve the target directly, including the lost visible energy.
    def residual(t):
        hidden = state(t)[3]
        return NU*(e.W+hidden)-.10*(v-hidden)

    times = dict(sigma_Z=tz, sigma_U=tu, latest=brentq(residual, 0, 40))
    return times, [state(tz)[3], state(tu)[3]]


def simulate():
    matches = read(POWER/'match.csv')+read(POWER/'retimed.csv')
    bath = read(BATH/'remap.csv')+read(BATH/'variation.csv')
    exits = {}
    for row in bath:
        k = key(row)
        shell, = [s for s in matches if s['m'] == M and s['n'] == 7 and key(s)[:3] == k[:3]]
        exits[k] = reconstruct(row, shell)

    jobs = [(k, 'fixed', 0) for k in exits]
    sample = [k for k in exits if k[:3] == ('0-16384', 1, .3) and k[3] in (round(1/3, 10), .6)]
    for k in sample:
        jobs.extend((k, 'exp', p) for p in (.01, .1, 1))
        jobs.extend((k, 'pow', p) for p in (2, 16, 64))
    if len(bath) != 45 or len(exits) != 45 or len(sample) != 2:
        raise ValueError('Unexpected history count')
    early = batch(jobs, exits, [exits[k].initial() for k, _, _ in jobs], 0, 40, True)
    states = early.y[:, -1].reshape(9, -1).T.tolist()
    charge_fields = {}
    for k in sample:
        for width in (.01, .05, .10, .20):
            job = (k, 'charged', width)
            state, fields = charged(exits[k], width)
            off = batch([job], exits, [state], fields['sigma_off'], 40)
            jobs.append(job)
            states.append(off.y[:, -1])
            charge_fields[job] = fields

    final = batch(jobs, exits, states, 40, 3600)
    return exits, jobs, early, final, charge_fields


def main():
    exits, jobs, early, final, charge_fields = simulate()
    saved = {}
    for table in ('weights', 'switches', 'charged'):
        data = read(HERE/(table+'.csv'))
        if table == 'weights' and len(data) != 45:
            raise ValueError('Expected 45 fixed histories')
        for row in data:
            job = key(row), row.get('profile', 'fixed'), row.get('parameter', 0)
            if job in saved:
                raise ValueError(('Duplicate row', job))
            saved[job] = (table, row)

    maxima = dict(weights=0., latest=0., switches=0., charged=0., max_after_010=0., trace=0.)
    for i, (job, state) in enumerate(zip(jobs, final.y[:, -1].reshape(9, -1).T)):
        k, mode, _ = job
        e = exits[k]
        z, u, a, v, w, trace, *moments = state
        maxima['trace'] = max(maxima['trace'], abs(((z*z+u*u)*a**4+v+w)/trace-1))
        if mode == 'fixed':
            group = 'weights'
            test, events = weights(e, i, v, early)
            for tag, b in zip(('vz', 'vu', 'exp1', 'exp3', 'exp10'), events+moments):
                test['b_'+tag] = b/v
                test['delta_'+tag] = NU*(e.W+b)/(v-b)
        else:
            group = 'charged' if mode == 'charged' else 'switches'
            gain = w-e.W
            test = dict(Q_exit=e.Q, X_exit=e.X, d_exit=e.drag, visible=v/e.E,
                        hidden_gain=gain/e.E, b_eff=gain/(v+gain), delta=NU*w/v,
                        K=e.K*sqrt(e.E/v), **charge_fields.get(job, {}))
            if mode == 'charged':
                late = v-test['visible_at_off']*e.E
                test['delta_after_001'] = NU*(w+.001*late)/(v-.001*late)
                cap = (.10*v-NU*w)/((NU+.10)*late)
                test['max_after_010'] = cap if cap >= 0 else ''
        table, row = saved[job]
        if table != group:
            raise ValueError(('Unexpected table', job, table))
        for name, value in test.items():
            expected = row[name]
            if expected == '' and value == '':
                continue
            if not expected or value == '':
                raise ValueError((job, name, value, expected))
            # A small residual budget amplifies errors in the total visible gain.
            err = abs(value/expected-1)
            budget = name in ('latest', 'max_after_010')
            label = name if budget else group
            if not err <= (BUDGET_TOL if budget else TOL):
                raise ValueError((job, name, value, expected))
            maxima[label] = max(maxima[label], err)
    if maxima['trace'] > 1e-9:
        raise ValueError('Total energy identity')
    print('Verified 45 fixed, 12 matched and 8 charged histories with Cartesian DOP853.')
    print(f'Relative tolerances {TOL:g}, latest and max_after_010 {BUDGET_TOL:g}, energy trace 1e-9')
    print('Max relative errors', ' '.join(f'{k}={v:.3g}' for k, v in maxima.items()))


if __name__ == '__main__':
    main()
