"""Check the screened exchange law in proper time with energy and charge densities."""
from math import log, sqrt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from persistence import G


def check(B, tp, t0):
    z0, u0, w0, _ = B.state(tp)
    H0 = sqrt(z0*z0 + u0*u0 + 2*w0)
    # Initial n/(F sqrt(rho_unit)). The evolved v is n/n0.
    scale = (2/3)*sqrt(B.g*w0/H0)

    def charge(w, v):
        target = G(t0)*v*v*(w0/w)**1.5
        assert 0 < target < G(1.)
        return brentq(lambda t: G(t)-target, 0., 1., xtol=1.e-15)

    def rhs(time, state):
        z, u, w, v, N, logS = state
        assert w > 0 and v > 0
        H = sqrt(z*z + u*u + 2*w)
        t = charge(w, v)
        x = .75*scale*v*u/w
        y = 3*t/(1+2*t)
        U = (x-y)/(1-y)
        force = 3*H*scale*v*U
        return (-B.m*u, B.m*z-3*H*u-force, force*u-4*H*w,
                force/scale-3*H*v, H, 3*H*U*U)

    def end(time, state):
        z, u, w = state[:3]
        return z*z-2*(u*u+w)

    def zero(time, state):
        return state[1]

    zero.direction = end.direction = -1
    zero.terminal = True
    sol = solve_ivp(rhs, (0., 20000.), (z0,u0,w0,1.,0.,0.), method='DOP853',
                    rtol=2e-12, atol=(1e-16,1e-16,1e-20,1e-16,1e-12,1e-12),
                    events=(end,zero), max_step=1.)
    assert sol.status == 1 and all(len(times)==1 for times in sol.t_events)
    out = {}
    for label, times, events in zip(('end','zero'), sol.t_events, sol.y_events, strict=True):
        z, u, w, v, N, logS = events[0]
        t = charge(w, v)
        H = sqrt(z*z + u*u + 2*w)
        direct = 3*N + .75*log((w/w0)*(1+2*t0)/(1+2*t))
        assert abs(direct-logS)<1.e-8
        out.update({'N_'+label:N, 't_'+label:t, 'w_'+label:w, 'u_'+label:u,
                    'H_'+label:H, 'n_'+label:v, 'time_'+label:times[0],
                    'entropy_'+label:logS})
    return out
