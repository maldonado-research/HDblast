"""Finite receiver response in the stationary-source HDblast example."""
from math import exp, pi, sin, sqrt, tanh
from scipy.integrate import solve_ivp

E, EDGE, W, D, F, GAMMA, DRAG = 1.8, .02, .8, .039, .03, 10., .05
ROOT = sqrt(GAMMA)


def beam(w, mass):
    if w <= 0 or w >= W:
        return 0.
    a = sqrt(1 + E**2)
    b = sqrt(a*a - mass / E**2)
    h = max(0., min(1., w / EDGE, (W-w) / EDGE))
    return .96*2*E*b*b*(a-b)*(4*b-2*a+1/a)*sin(.5*pi*h)**2


def run(tau, eta=1., tight=False, method='Radau', stop_at=95., track=None):
    """Wall proper time throughout. Integrate H and check the constraint."""
    if tau < 0 or not 0 <= eta <= 1:
        raise ValueError((tau, eta))

    def state(y):
        n, H, w, m, phi, v, r, stress = y
        z = .5*exp(-n)
        b = tanh(phi/F)
        stored = tau*stress**2/(2*GAMMA)
        rho = r + .5*v*v + D*b*b + stored
        energy = rho*(2+rho)+m*z**4
        x = 1+rho+H
        power = beam(w, m)
        light = sqrt(.5*power*z**5)/x
        target = 2*ROOT*eta*light-GAMMA*v
        force = stress if tau else target
        heat = (eta*light-force/ROOT)**2 + (1-eta**2)*light**2 + DRAG*v*v
        hdot = z*z - 2*m*z**4 - (1+rho)*(3*v*v+4*r) - light**2
        rhs = (H, hdot, z/x, -power*z/x, v,
               force-(3*H+DRAG)*v-2*D*b*(1-b*b)/F,
               heat-4*H*r, (target-stress)/tau if tau else 0.)
        return rhs, (H*H+hdot, 2*r/energy, H*H+z*z-energy, stored, light, force, heat)

    def rhs(t, y):
        return state(y)[0]

    def acceleration(t, y):
        return state(y)[1][0]

    def slow(t, y):
        return y[1]-.01

    def cap(t, y):
        return y[0]-stop_at

    def turn(t, y):
        return y[5]

    def radiation(t, y):
        return state(y)[1][1]-.99

    slow.terminal = cap.terminal = True
    turn.direction = -1
    radiation.direction = 1
    y = [0., .5, 0., 8., 0., 0., 0., 0.]
    t = 0.
    crossings = []
    output = {}
    error = 0.
    status = 'time'

    def row(t, y):
        acc, share, _, stored, light, force, heat = state(y)[1]
        return (t, *y[:7], force, stored, light, heat, acc, share)

    for edge in (EDGE, W-EDGE, W, None):
        def end(t, y):
            return y[2]-edge
        end.terminal = True
        events = [acceleration, slow, cap, turn, radiation]
        if edge:
            events.append(end)
        sol = solve_ivp(rhs, (t, 420.), y, method=method, dense_output=track is not None, events=events,
                        rtol=2e-11 if tight else 2e-9, atol=2e-14 if tight else 2e-12,
                        max_step=(.01 if edge else .2)/(2 if tight else 1))
        assert sol.success, sol.message
        if track is not None:
            track.append(sol.sol)
        assert min(sol.y[6]) > -1e-11 and min(sol.y[3]) > 0
        error = max(error, max(abs(state(p)[1][2]) for p in sol.y.T))
        for i, tag in enumerate(('acc','slow','cap','turn','rad')):
            for instant, point in zip(sol.t_events[i], sol.y_events[i]):
                if instant < 1e-9:
                    continue
                if tag == 'acc':
                    crossings.append(row(instant, point))
                elif tag == 'rad':
                    output[tag] = row(instant, point)
                elif tag == 'turn':
                    output.setdefault(tag, row(instant, point))
        t, y = sol.t[-1], sol.y[:, -1]
        if len(sol.t_events[1]):
            status = 'slow'
            break
        if len(sol.t_events[2]):
            status = 'cap'
            break
        if edge:
            assert abs(y[2]-edge)<1e-9
            if edge == W:
                output['off'] = row(t,y)
    output['cut'] = row(t,y)
    assert (len(crossings)%2 == 1) == (output['cut'][-2] > 0)
    if len(crossings)%2:
        crossings.append(output['cut'])
    gain = 0.
    for start, finish in zip(crossings[::2], crossings[1::2]):
        if finish[1]-start[1] > gain:
            output['start'], output['end'] = start, finish
            gain = finish[1]-start[1]
    return gain, status, error, output
