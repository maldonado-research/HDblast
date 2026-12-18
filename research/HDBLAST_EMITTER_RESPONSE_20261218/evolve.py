"""Conditional evolution of a responding stiff emitter and an absorbing wall.

Run python3 -I -B evolve.py. Only the Python standard library is used.
The independent variable is s = 1/2 - 1/a. A common Schwarzschild time
synchronizes launch in the gap. Emitter proper time and retarded time start
at launch. Wall conformal time starts when the first emitted ray arrives.

The prescribed response and flux laws are model assumptions. The refinement
test compares numerical solutions on this finite interval.
"""
from math import fsum, sqrt
from typing import NamedTuple

E = 1.8
G = (3 + 2*E**2)/(E*sqrt(1 + E**2))
B = 9/8
ARRIVAL = 2.466748130148286809443265913818
S0 = .5 - 1/ARRIVAL
SF = 1/3
STEPS = (32, 64, 128, 256, 512, 1024)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def simpson(f, left, right, n=1024):
    step = (right-left)/n
    return step/3 * (f(left) + f(right) + fsum(
        (2 + 2*(i % 2))*f(left+i*step) for i in range(1, n)))


def first_light():
    # The receiver is empty until arrival. The gap still has mass 8.
    def H(s):
        q = .5 - s
        return sqrt(B**2 - 1 - q*q + 8*q**4)

    gap = simpson(lambda r: 1/(1+r*r-8/r**2), E, 2)
    delay = simpson(lambda s: 1/((B+H(s))*H(s)), 0, S0)
    check(abs(gap-delay) < 1e-13, 'first-light retarded time')
    return gap, simpson(lambda s: 1/H(s), 0, S0)


def verify_c_identity():
    # Set q=h(z-1/2). The acceleration gives A_dot=v*(3A/r-g-q).
    # Differentiating C=(A-gr/2)/r^3 gives 2r^4 C_dot = v times
    # the linear form below in (A,gr,qr). Check on a basis over the
    # integers. No division by v is needed, even at a turning point.
    for a, gr, qr in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        linear = 2*(3*a-gr-qr) - gr - 3*(2*a-gr)
        check(linear == -2*qr, 'exact C derivative identity')


class State(NamedTuple):
    r: float
    v: float
    z: float
    mu: float
    tau: float              # emitter proper time
    u: float
    Y: float                # total comoving radiation
    eta: float              # conformal time since arrival
    b: float                # hidden minus visible
    coherence: float
    action: float           # integral of (z-1/2)*v/r^3 in emitter proper time
    emitted: float          # local energy from both emitters
    emit_work: float        # signed mechanical work by both emitters
    heat: float             # local energy arriving at the wall
    wall_work: float
    mass_cost: float        # loss of mu beyond 2 B Y
    gain: float             # integrated upward response rate
    loss: float             # integrated downward response rate

    @property
    def visible(self):
        return (self.Y-self.b)/2


def source(r, v, mu):
    A = sqrt(1 + r*r + v*v)
    D = sqrt(A*A - mu/r**2)
    return A, D, (A-D)/(2*r)


def C(r, v):
    return (sqrt(1+r*r+v*v)-G*r/2)/r**3


def add(state, derivative, step):
    return State(*(x+step*y for x, y in zip(state, derivative, strict=True)))


def solve(h, T, initial_speed, steps):
    check(T > 0 and steps > 0, 'positive response time and step count')
    state = State(E, initial_speed, .5, 8., *([0.]*14))
    C0 = C(E, initial_speed)
    energy0 = 2*E**3*source(E, initial_speed, 8)[2]
    max_local_error = 0.

    def rhs(s, data):
        nonlocal max_local_error
        a = 1/(.5-s)
        r, v, z, mu = data.r, data.v, data.z, data.mu
        check(0 < r < a and 0 < mu <= 8 and 1+r*r-mu/r**2 > 0,
              'emitter order, mass or exterior horizon')
        # For positive r,T the response points inward at z=0 and z=1.
        # Test all RK stages directly, without clipping.
        check(0 < z < 1, 'response outside its physical interval')
        up = (E/r)**3*(1-z)/(2*T)
        down = z/(2*T)
        feedback = h*(z-.5)
        A, D, sigma = source(r, v, mu)
        flux = sigma*(G-8*sigma+feedback)
        accel = 3*A*A/r - r - A*(G+feedback)
        mdot = -4*r**3*flux*(D+v)
        check(sigma > 0 and flux > 0 and D+v > 0, 'outgoing branch')

        # Israel pressure from the jump of the two time curvatures.
        # mdot is per unit emitter proper time, so mu_u = mdot*(D+v).
        inner = (accel+r)/A
        outer = (accel+r+mu/r**3-mdot/(2*r*r*(D+v)))/D
        pressure = (outer-inner+2*(D-A)/r)/6
        force = -sigma*(outer+inner)/2 + 3*pressure*(A+D)/(2*r)
        Adot = v*inner
        Ddot = (v*(accel+r+mu/r**3)-mdot/(2*r*r))/D
        sigmadot = (Adot-Ddot)/(2*r) - sigma*v/r
        cdot = (Adot-G*v/2)/r**3 - 3*v*C(r,v)/r
        local = max(abs(pressure-sigma), abs(force-flux),
                    abs(sigmadot+3*v*(sigma+pressure)/r+flux),
                    abs(cdot+feedback*v/r**3))
        max_local_error = max(max_local_error, local)
        check(abs(pressure) <= sigma+2e-14 and local < 2e-14,
              'dominant energy condition, force, continuity or C derivative')

        R = data.Y/a**4
        H = sqrt((B+R)**2 - 1 - 1/a**2 + mu/a**4)
        du = 1/((B+R+H)*H)
        dtau = (D+v)*du
        dmu = mdot*dtau
        dY = -dmu/(2*(B+R+H))
        db = dY + (4*data.coherence-2*data.b)/H
        dc = (-4*data.b-2*data.coherence)/H
        check(dY > 0 and H > 0 and data.Y >= 0, 'receiver branch')
        return State(v*dtau, accel*dtau, (up-down)*dtau, dmu, dtau,
                     du, dY, 1/H, db, dc, (z-.5)*v*dtau/r**3,
                     2*r**3*flux*dtau, 6*r*r*sigma*v*dtau,
                     dY/a, data.Y, 2*(H+R)*dY, up*dtau, down*dtau)

    step = (SF-S0)/steps
    for i in range(steps):
        s = S0 + i*step
        k1 = rhs(s, state)
        k2 = rhs(s+step/2, add(state, k1, step/2))
        k3 = rhs(s+step/2, add(state, k2, step/2))
        k4 = rhs(s+step, add(state, k3, step))
        delta = (a+2*b+2*c+d for a, b, c, d in zip(k1, k2, k3, k4))
        state = add(state, delta, step/6)
        check(state.b**2 + state.coherence**2 <= state.Y**2 + 1e-13,
              'hidden and visible population positivity')
    rhs(SF, state)
    q = state
    energy = 2*q.r**3*source(q.r, q.v, q.mu)[2]
    errors = (abs(C(q.r,q.v)-C0+h*q.action),
              abs(energy0-energy-q.emitted-q.emit_work),
              abs(q.heat-q.wall_work-q.Y/6),
              abs(8-q.mu-2*B*q.Y-q.mass_cost),
              abs(q.z-.5-q.gain+q.loss))
    return state, errors, max_local_error


def main():
    verify_c_identity()
    gap, before = first_light()
    print('Conditional response-law integration to a = 6')
    print(f'Gap retarded delay {gap:.15f}, pre-arrival conformal time {before:.15f}')
    print('  h   T    v0       r             v             z             mu'
          '            Y             visible Y     tau_e')
    changes = [0.]*(len(STEPS)-1)
    checks = [0.]*6
    stationary, uncoupled = [], {}
    for h in (0., 1., 1.5, -1.):
        for T in (.1, 1.):
            for v0 in (-.01, 0., .01):
                prev = None
                for i, n in enumerate(STEPS):
                    q, errors, local = solve(h, T, v0, n)
                    if prev is not None:
                        change = max(abs(x-y) for x,y in zip(q,prev))
                        changes[i-1] = max(changes[i-1], change)
                    prev = q
                checks = [max(x,y) for x,y in zip(checks, (*errors,local))]
                values = q.r, q.v, q.z, q.mu, q.Y, q.visible, q.tau
                if v0 == 0:
                    stationary.append(values)
                    check(abs(q.r-E)+abs(q.v)+abs(q.z-.5) < 1e-13,
                          'stationary emitter limit')
                if h == 0:
                    # Residence time affects z but cannot act back on the motion.
                    common = q.r, q.v, q.mu, q.Y, q.visible, q.tau
                    ref = uncoupled.setdefault(v0, common)
                    check(max(abs(x-y) for x,y in zip(common,ref)) < 1e-13,
                          'h=0 receiver independence from T')
                print(f'{h:4.1f} {T:3.1f} {v0:+.2f}',
                      *(f'{x: .10f}' for x in values))
    check(max(max(row)-min(row) for row in zip(*stationary)) < 1e-13,
          'stationary h and T independence')
    W = 3/E**2+1/(1+E**2)
    d = W-3*sqrt(1+E**2)/(4*E)
    optimum = 2*sqrt(d)/(W+d)
    q, errors, local = solve(1., optimum, .01, 1024)
    check(max(*errors, local) < 2e-11, 'optimal response balances')
    check(abs(q.visible-.269734817239) < 1e-11, 'visible at optimal response')
    print('At fastest radial decay, h=1, v0=.01. T, speed, time, Y, visible Y')
    print(*(f'{x:.13g}' for x in (optimum, q.v, q.tau, q.Y, q.visible)))
    print('Emitted, source work, received, wall work, excess mass cost')
    print(*(f'{x:.13g}' for x in (q.emitted, q.emit_work, q.heat, q.wall_work, q.mass_cost)))
    print('Max state changes from successive doublings', STEPS,
          *(f'{x:.3e}' for x in changes))
    print('Max errors in C, emitter energy, wall energy, mass, response,',
          'local identities', *(f'{x:.3e}' for x in checks))
    check(all(12 < a/b < 20 for a,b in zip(changes,changes[1:])),
          'fourth-order refinement')
    check(changes[-1] < 2e-10 and max(checks) < 2e-11, 'terminal checks')


if __name__ == '__main__':
    main()
