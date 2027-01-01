"""Independent proper-time integration on the expanding B=1 branch."""
from math import exp, sqrt, tanh
from scipy.integrate import solve_ivp


A, DELTA, GAMMA, D, F = .552, .05, .05, .1, .05


def geometry(y):
    n, mass, phi, v, r = y
    x = .25 * exp(-2*n)  # R^(-2)
    u = mass*x*x
    z = tanh(phi/F)
    rho = .5*v*v + D*z*z + r
    energy = rho*(2 + rho) + u
    # Evaluate the positive root at every stage. No H evolution or clipping.
    return x, u, z, rho, energy, sqrt(energy - x)


def acceleration(t, y):
    _, u, _, rho, energy, _ = geometry(y)
    return energy - 2*u - (1+rho)*(3*y[3]**2 + 4*y[4])


def turn(t, y):
    return y[3]


def wall(t, y):
    return y[4] - .99*geometry(y)[3]


def radiation(t, y):
    return 2*y[4] - .99*geometry(y)[4]


def fraction_rate(t, y):
    """Proper-time derivative of the linear radiation share after shutoff."""
    v, r = y[3:]
    _, u, _, rho, energy, h = geometry(y)
    dr = GAMMA*v*v - 4*h*r
    dE = -2*h*((1+rho)*(3*v*v + 4*r) + 2*u)
    return 2*(dr - r*dE/energy)/energy


turn.direction = -1
acceleration.terminal = 2  # stop at the first downcrossing after the upcrossing


def integrate(rtol, cap):
    def rhs(t, y):
        v, r = y[3:]
        x, _, z, rho, _, h = geometry(y)
        s = t/DELTA
        j = 30*A*s**2*(1-s)**2/DELTA if 0 < s < 1 else 0.
        dm = -2*(1+rho+h)*j*v/(x*x) if j else 0.
        dv = j - (3*h + GAMMA)*v - 2*D*z*(1-z*z)/F
        return h, dm, v, dv, GAMMA*v*v - 4*h*r

    def segment(t, y, end, step, *events):
        sol = solve_ivp(rhs, (t, end), y, method='DOP853', max_step=step,
                        rtol=rtol, atol=rtol*1e-5, events=events)
        assert sol.success, sol.message
        assert sol.y[1].min() > 0 and sol.y[4].min() >= 0
        return sol

    pulse = segment(0., [0., 8., 0., 0., 0.], DELTA, DELTA/32)
    after = pulse.y[:, -1]
    assert pulse.y[3].min() >= 0 and acceleration(DELTA, after) < 0
    climb = segment(DELTA, after, 500., cap, acceleration, turn)
    boundaries, turns = climb.t_events
    assert len(boundaries) == 2 and len(turns) == 1
    assert boundaries[0] < turns[0] < boundaries[1]
    assert acceleration(turns[0], climb.y_events[1][0]) > 0
    assert climb.y_events[0][1, 0] - climb.y_events[0][0, 0] > 60
    points = dict(pulse=(DELTA, after),
                  onset=(boundaries[0], climb.y_events[0][0]),
                  turn=(turns[0], climb.y_events[1][0]),
                  exit=(boundaries[1], climb.y_events[0][1]))
    # Continue through the near-threshold oscillation to resolve recrossings.
    end, y = points['exit']
    assert wall(end, y) < 0 and radiation(end, y) < 0
    tail = segment(end, y, 500., cap/2, wall, radiation)
    assert [len(ts) for ts in tail.t_events] == [1, 3]
    for name, times, states in zip(('wall', 'radiation'), tail.t_events, tail.y_events):
        for k, (t, state) in enumerate(zip(times, states), 1):
            points[name+str(k)] = (t, state)
    for k, sign in enumerate((1, -1, 1), 1):
        assert sign*fraction_rate(*points['radiation'+str(k)]) > 0
    # Resolve the small overshoot and dip by a short, finer integration.
    local = segment(*points['radiation1'], points['radiation3'][0], cap/40, fraction_rate)
    assert len(local.t_events[0]) == 2
    for i, name in enumerate(('peak', 'dip')):
        points[name] = (local.t_events[0][i], local.y_events[0][i])
    assert radiation(*points['peak']) > 0 > radiation(*points['dip'])
    points['cut'] = (tail.t[-1], tail.y[:, -1])
    assert radiation(*points['cut']) > 0
    return dict(sorted(points.items(), key=lambda item: item[1][0]))


def values(t, y):
    n, mass, phi, v, r = y
    x, _, _, rho, energy, h = geometry(y)
    return t, n, mass, phi, v, r, h, r/rho, 2*r/energy, x/h**2


def audit():
    coarse = integrate(2e-11, .08)
    fine = integrate(2e-13, .04)
    assert coarse.keys() == fine.keys()
    print(f'A={A:g}  event, t, N, m, phi, v, r, H, r/rho, 2r/E, abs(Omega_K)')
    for name, point in fine.items():
        print(name, *(f'{a:.13g}' for a in values(*point)))
    print('accelerating e-folds', fine['exit'][1][0] - fine['onset'][1][0])
    for i, label in enumerate(('t', 'N')):
        error = max(abs(values(*coarse[k])[i]-values(*fine[k])[i]) for k in fine)
        print(f'max absolute change in {label} on refinement {error:.4g}')
        assert error < 1e-6


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    audit()
