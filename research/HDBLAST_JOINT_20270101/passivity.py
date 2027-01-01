"""Check the equal-response bound in the original bulk and hot variables."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import cos, hypot, pi, sin, sqrt, tanh

import numpy as np
from scipy.integrate import solve_ivp


def check_identity():
    # Multiply the differentiated identity by Gamma. Set u = sqrt(gamma)*l,
    # B = F_B, E = F_E, Z = sqrt(Gamma)*(s*y_+ + c*y_-).
    # For fixed couplings the residual is a homogeneous quadratic in four
    # variables. Test the four squares and all six cross terms exactly.
    g, h = Fraction(10), Fraction(1, 20)
    k = 2*h/(g+h)
    assert k*k*g/h == Fraction(800, 40401)
    for i, j in combinations_with_replacement(range(4), 2):
        u, B, E, v = [(n == i) + (n == j) for n in range(4)]
        dB, dE = 2*u-g*v-B, -h*v-E  # tau times the force derivatives
        Z, dZ = k*(B+E)-E, k*(dB+dE)-dE
        assert E*E + E*dE + k*h*(B+E)*v + Z*dZ + (Z-k*u)**2 == (k*u)**2
    print('Exact quadratic identity and fraction 800/40401 verified')


GAMMA, HOT = 10., .05
CAP = 4*GAMMA*HOT/(GAMMA+HOT)**2
TAU = .00343
DEPTH, WIDTH = .039, .03


def check_peak():
    mass2 = 2*DEPTH/WIDTH**2
    b = 1-(GAMMA+HOT)*TAU-mass2*TAU**2
    w = sqrt(2*mass2/(b+hypot(b, 2*TAU*sqrt(mass2))))
    # Solve for velocity, bulk force, hot force with unit incident amplitude.
    p = -1j*w
    d = 1+TAU*p
    matrix = [[p+mass2/p, -1, -1], [GAMMA, d, 0], [HOT, 0, d]]
    _, bulk, hot = np.linalg.solve(matrix, [0, 2*sqrt(GAMMA), 0])
    power = abs(hot)**2/HOT
    assert abs(power-CAP) < 1.e-15
    assert abs(abs(bulk/sqrt(GAMMA)-1)**2+power-1) < 3.e-15
    print('Linear resonance, hot fraction', w, power)


def check_pulse(tau, expansion):
    # Integrate forces directly. Accumulate input, outputs, work of damping
    # and the residual output square as extra dynamical variables.
    k = 2*HOT/(GAMMA+HOT)

    def rhs(t, state):
        phi, v, B, E = state[:4]
        H = expansion*(1+.5*sin(t))
        l = sin(pi*t/3)**2*(.46*cos(8*t+.4*t*t)+.14*sin(27*t)) if t < 3 else 0.
        u = sqrt(GAMMA)*l
        bulk, hot = 2*u-GAMMA*v, -HOT*v
        if tau:
            dB, dE = (bulk-B)/tau, (hot-E)/tau
        else:
            B, E, dB, dE = bulk, hot, 0., 0.
        x = tanh(phi/WIDTH)
        force = B+E-3*H*v-2*DEPTH*x*(1-x*x)/WIDTH
        return (v, force, dB, dE, l*l, (B-u)**2/GAMMA, E*E/HOT,
                3*H*v*v, (k*(B+E-u)-E)**2/HOT)

    sol = solve_ivp(rhs, (0, 6), np.zeros(9), method='DOP853', max_step=.02,
                    rtol=2.e-11, atol=2.e-14)
    assert sol.success, sol.message
    phi, v, B, E, I, reflected, heat, damping, residual = sol.y
    field = .5*v*v+DEPTH*np.tanh(phi/WIDTH)**2
    work = field+damping
    m_hot = .5*tau*E*E/HOT
    total = reflected+heat+work+m_hot+.5*tau*B*B/GAMMA
    bound = heat+m_hot+k*work+residual+.5*tau*(k*(B+E)-E)**2/HOT
    error = max(abs(total-I).max(), abs(bound-CAP*I).max())
    assert error < 2.e-10*I[-1]
    assert np.max(heat+m_hot-CAP*I) < 2.e-10*I[-1]
    assert np.max(abs(phi)) > .5*WIDTH
    print('tau, H scale, hot fraction, max absolute balance error',
          tau, expansion, heat[-1]/I[-1], error)


if __name__ == '__main__':
    check_identity()
    check_peak()
    for lag in (0., TAU, .15):
        for scale in (0., .35):
            check_pulse(lag, scale)
