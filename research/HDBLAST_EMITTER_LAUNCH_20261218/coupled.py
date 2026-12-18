"""Moving stiff emitter and absorbing wall in s = 1/2 - 1/a.

Run python3 -I -B coupled.py. Only the Python standard library is used.
The gap has common Schwarzschild time at launch. Retarded time u is zero
on the first emitted ray. Surface energies use both faces per solid angle.
"""
from math import fsum, sqrt
from typing import NamedTuple

E = 1.8
G = (3+2*E**2)/(E*sqrt(1+E**2))
B = 9/8
ARRIVAL = 2.466748130148286809443265913818
S0 = .5-1/ARRIVAL
SF = 1/3


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def simpson(f, left, right, n=1024):
    step = (right-left)/n
    return step/3*(f(left)+f(right)+fsum(
        (2+2*(i % 2))*f(left+i*step) for i in range(1, n)))


def first_light():
    # Before arrival the receiver is empty and mu = 8 throughout the gap.
    def H(s):
        q = .5-s
        return sqrt(B**2-1-q*q+8*q**4)

    gap = simpson(lambda r: 1/(1+r*r-8/r**2), E, 2)
    delay = simpson(lambda s: 1/((B+H(s))*H(s)), 0, S0)
    check(abs(gap-delay) < 1e-13, 'first-light retarded time')
    return gap, simpson(lambda s: 1/H(s), 0, S0)


class State(NamedTuple):
    r: float
    speed: float
    mu: float
    tau: float             # emitter proper time since launch
    u: float
    Y: float               # total comoving radiation
    eta: float             # conformal time since arrival
    b: float               # hidden minus visible
    coherence: float
    action: float          # integral of speed^2/r^3 in emitter proper time
    emitted: float         # local energy from the two emitters
    emit_work: float       # signed mechanical work by the two emitters
    heat: float            # local energy arriving at the wall
    wall_work: float
    mass_cost: float       # loss of mu beyond 2 B Y

    @property
    def visible(self):
        return (self.Y-self.b)/2


def source(r, speed, mu):
    A = sqrt(1+r*r+speed*speed)
    D = sqrt(A*A-mu/r**2)
    return A, D, (A-D)/(2*r)


def invariant(r, speed):
    return (sqrt(1+r*r+speed*speed)-G*r/2)/r**3


def add(state, derivative, step):
    return State(*(x+step*y for x,y in zip(state, derivative)))


def solve(beta, initial_speed, steps):
    state = State(E, initial_speed, 8., *([0.]*12))
    C0 = invariant(E, initial_speed)
    energy0 = 2*E**3*source(E, initial_speed, 8)[2]
    max_local_error = 0.

    def rhs(s, z):
        nonlocal max_local_error
        a = 1/(.5-s)
        r, w, mu = z.r, z.speed, z.mu
        check(0 < r < a and 0 < mu <= 8 and 1+r*r-mu/r**2 > 0,
              'emitter order, mass or exterior horizon')
        A, D, sigma = source(r, w, mu)
        flux = sigma*(G-8*sigma+beta*w)
        accel = 3*A*A/r-r-A*(G+beta*w)
        mdot = -4*r**3*flux*(D+w)
        check(sigma > 0 and flux > 0 and D+w > 0, 'outgoing branch')

        # Israel pressure from the jump of the two time curvatures.
        # mdot is per unit emitter proper time, so mu_u = mdot*(D+w).
        inner = (accel+r)/A
        outer = (accel+r+mu/r**3-mdot/(2*r*r*(D+w)))/D
        pressure = (outer-inner+2*(D-A)/r)/6
        force = -sigma*(outer+inner)/2+3*pressure*(A+D)/(2*r)
        Adot = w*inner
        Ddot = (w*(accel+r+mu/r**3)-mdot/(2*r*r))/D
        sigmadot = (Adot-Ddot)/(2*r)-sigma*w/r
        cdot = (Adot-G*w/2)/r**3-3*w*invariant(r,w)/r
        local = max(abs(pressure-sigma), abs(force-flux),
                    abs(sigmadot+3*w*(sigma+pressure)/r+flux),
                    abs(cdot+beta*w*w/r**3))
        max_local_error = max(max_local_error, local)
        check(abs(pressure) <= sigma+2e-14 and local < 2e-14,
              'DEC, force, continuity or C derivative')

        R = z.Y/a**4
        H = sqrt((B+R)**2-1-1/a**2+mu/a**4)
        x = B+R+H
        du = 1/(x*H)
        dtau = (D+w)*du
        dmu = mdot*dtau
        dY = -dmu/(2*x)
        db = dY+(4*z.coherence-2*z.b)/H
        dc = (-4*z.b-2*z.coherence)/H
        check(dY > 0 and H > 0 and z.Y >= 0, 'receiver branch')
        return State(w*dtau, accel*dtau, dmu, dtau, du, dY, 1/H, db, dc,
                     w*w*dtau/r**3, 2*r**3*flux*dtau, 6*r*r*sigma*w*dtau,
                     dY/a, z.Y, 2*(H+R)*dY)

    step = (SF-S0)/steps
    for i in range(steps):
        s = S0+i*step
        k1 = rhs(s, state)
        k2 = rhs(s+step/2, add(state,k1,step/2))
        k3 = rhs(s+step/2, add(state,k2,step/2))
        k4 = rhs(s+step, add(state,k3,step))
        state = add(state, (a+2*b+2*c+d for a,b,c,d in zip(k1,k2,k3,k4)), step/6)
        check(state.b**2+state.coherence**2 <= state.Y**2+1e-13,
              'hidden and visible population positivity')
    rhs(SF,state)
    z = state
    energy = 2*z.r**3*source(z.r,z.speed,z.mu)[2]
    errors = (abs(invariant(z.r,z.speed)-C0+beta*z.action),
              abs(energy0-energy-z.emitted-z.emit_work),
              abs(z.heat-z.wall_work-z.Y/6),
              abs(8-z.mu-2*B*z.Y-z.mass_cost))
    return state, errors, max_local_error


def main():
    gap, before = first_light()
    print(f'Gap retarded delay {gap:.15f}, pre-arrival conformal time {before:.15f}')
    print('beta  w0       r             w             mu            u             '
          'tau           eta           Y             visible Y     visible R')
    changes = [0.]*4
    checks = [0.]*5
    stationary = []
    for beta in (-1, 0, 1):
        for w0 in (-.01, 0., .01):
            prev = None
            for i,n in enumerate((32,64,128,256,512)):
                z, errors, local = solve(beta,w0,n)
                if prev is not None:
                    changes[i-1] = max(changes[i-1],
                                       max(abs(a-b) for a,b in zip(z,prev)))
                prev = z
            checks = [max(x,y) for x,y in zip(checks,(*errors,local))]
            if w0 == 0:
                stationary.append(z)
                check(abs(z.r-E)+abs(z.speed) < 1e-13, 'static emitter limit')
            values = z.r,z.speed,z.mu,z.u,z.tau,z.eta,z.Y,z.visible,z.visible/6**4
            print(f'{beta:4d} {w0:+.2f}', *(f'{x: .10f}' for x in values))
    check(max(max(row)-min(row) for row in zip(*stationary)) < 1e-13,
          'stationary beta independence')
    print('Max state changes from successive doublings 32 to 512',
          *(f'{x:.3e}' for x in changes))
    print('Max errors in C, emitter energy, wall energy, mass, local identities',
          *(f'{x:.3e}' for x in checks))
    check(all(12 < a/b < 20 for a,b in zip(changes,changes[1:])),
          'fourth-order refinement')
    check(changes[-1] < 2e-10 and max(checks) < 2e-11, 'terminal checks')


if __name__ == '__main__':
    main()
