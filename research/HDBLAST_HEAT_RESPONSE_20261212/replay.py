"""Post-pulse integration in a rapidity coordinate, independent of the launch code."""
from math import acosh, cosh, exp, log, sqrt, tanh

import numpy as np
from scipy.integrate import solve_ivp

HEIGHT = 0.01272
CREST = 0.0012
WIDTH = 0.00003
MASS2 = 0.0025
SPAN = sqrt(2*HEIGHT/MASS2)
MINIMUM = CREST + WIDTH/2 + SPAN


def _state(z, branch):
    theta, _, q, u, x, r, m = z
    # Continue each analytic branch over trial steps and restart at each join.
    if branch == 0:
        phi = q
        w = phi/CREST
        v = HEIGHT*w**2*(3-2*w)
        dv = (6*HEIGHT/CREST)*w*(1-w)
    elif branch == 1:
        phi = q
        w = (phi-CREST)/WIDTH
        d = SPAN-WIDTH*w**3*(1-w/2)
        v = MASS2*d**2/2
        dv = -MASS2*d*w**2*(3-2*w)
    else:
        phi = q + MINIMUM
        v = MASS2*q**2/2
        dv = MASS2*q
    e = v + (u*u + x*x)/2 + r
    scale = sqrt(m + e*(2+e))
    h = scale*tanh(theta)
    loss = 95**2 * (1e12*phi**2 + 0.01)**(-0.2) / (1+(1e6*phi/69)**2)**2
    return e, scale, h, loss, dv


def check(tail, lam, end=5000., *, rtol=2e-10):
    """Follow one trajectory crossing both joins. None denotes local heating."""
    a, phi, u, x, r, m = [tail[k] for k in ('a', 'phi', 'u', 'x', 'r', 'mu')]
    if not (tail['H'] < 0 and a*a > 2*m >= 0 and r >= 0 and 0 < phi < CREST and end > 0):
        raise ValueError('Use a contracting cut on the first climb')
    if not ((lam is None and x == 0) or (lam is not None and lam > 0)):
        raise ValueError('Check relaxation rate and initial reservoir')
    g = None if lam is None else sqrt(lam)
    z = np.array([0., log(a), phi, u, x, r, m/a**4])
    z[0] = -acosh(a*_state(z, 0)[1])
    t = residual = 0.
    record = {}

    def equations(t, state):
        e, scale, h, loss, dv = _state(state, branch)
        _, _, _, u, x, r, m = state
        if g is None:
            drag, dx, heat = u, 0., u*u
        else:
            drag, dx, heat = g*x, g*u-(lam+2*h)*x, lam*x*x
        leak = loss*u*u
        accel = e*(2+e) - m - (1+e)*(3*u*u+2*x*x+4*r) - leak
        return [accel/scale, h, u, -dv-(3*h+loss)*u-drag,
                dx, heat-4*h*r, 2*(1+e-h)*leak-4*h*m]

    def turn(t, state):
        return state[0]

    def lock(t, state):
        # This event is applied only while contracting.
        scale = _state(state, branch)[1]
        return (scale/cosh(state[0]))**2 - 2*state[6]

    def join(t, state):
        return state[2] - (CREST + branch*WIDTH)

    join.terminal = lock.terminal = turn.terminal = True
    join.direction = 1
    lock.direction = -1
    for phase in range(5):
        branch = min(phase, 2)
        turn.direction = -1 if phase == 3 else 1
        events = ((join, lock, turn) if branch < 2 else
                  (turn,) if phase == 3 else (turn, lock))
        # Before the shoulder exit these examples must pass both joins promptly.
        until = min(end, 0.15) if branch < 2 else end
        sol = solve_ivp(equations, (t, until), z, method='Radau', rtol=rtol,
                        atol=rtol*np.array([1e-5, 1e-4, 1e-7, 1e-8, 1e-9, 1e-12, 1e-31]),
                        max_step=(1e-4, 2e-5, 2.)[branch], events=events)
        if not sol.success:
            raise ArithmeticError(sol.message)
        for point in sol.y.T:
            scale = _state(point, branch)[1]
            n = log(cosh(point[0])/scale)
            residual = max(residual, abs(n-point[1]))
            if (point[5] < 0 or point[6] < 0 or 1+exp(-2*n) <= point[6]
                    or (branch < 2 and point[3] <= 0)
                    or (branch == 2 and point[2] < -SPAN + WIDTH/2 - 1e-14)):
                raise ArithmeticError('Invalid density, exterior or field branch')
        t, z = sol.t[-1], sol.y[:, -1].copy()
        if residual > 1e-7 or not np.isfinite(z).all():
            raise ArithmeticError(('Invalid integrated radius or solution', residual))
        _, scale, h, _, _ = _state(z, branch)
        if branch < 2:
            if not len(sol.t_events[0]):
                raise ArithmeticError('Expected to clear both joins before a turn or lock')
            if branch == 1:
                z[2] = WIDTH/2 - SPAN
            continue
        if phase != 3 and len(sol.t_events[1]):
            if h >= 0:
                raise ArithmeticError('Lock event outside contraction')
            record['lock'] = float(t)
            break
        if phase == 2 and len(sol.t_events[0]):
            record.update(turn=float(t), radius=1/scale)
        elif phase == 3 and len(sol.t_events[0]):
            record.update(maximum=float(t), max_radius=1/scale)
            if lock(t, z) <= 0:
                raise ArithmeticError('Check lock already at maximum')
        elif phase == 3 and t == end and h > 0:
            break
        else:
            raise ArithmeticError('Unexpected sequence of expansion events')
    return dict(record, H=h, loga=log(cosh(z[0])/scale), r=float(z[5]),
                x=float(z[4]), m=float(z[6]), max_log_error=float(residual))
