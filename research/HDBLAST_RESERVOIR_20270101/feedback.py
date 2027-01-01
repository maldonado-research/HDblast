"""Late emission from the expanding wall with prescribed stress moments."""
import sys
from math import exp, inf, isclose, pi, sqrt, tanh
from pathlib import Path

from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from heat import B, BAND, DRAG, G, GAMMA, START, STATE, TAU, fraction, row, run
from wall import D, F as WIDTH

THERMAL = 3*pi/16
CASES = ((0., inf, THERMAL), (.0001, inf, THERMAL), (.001, inf, THERMAL),
         (1., inf, THERMAL), (1., inf, 1.), (1., BAND, THERMAL), (1., BAND, 1.))
ELL = row(STATE/'state.csv')['ell']


def density(phi, v, force, r):
    return D*tanh(phi/WIDTH)**2 + v*v/2 + TAU*force**2/(2*GAMMA) + r


def loss(eps, cutoff, r):
    TL = (180*r/(pi**2*G))**.25*sqrt(ELL)
    return 4*eps*B*TL*r*fraction(cutoff/TL)


def heating(v, force):
    return force**2/GAMMA + DRAG*v**2


def solve(start, eps, cutoff, ratio, constrained):
    N0, original_H, _, m, phi0, v0, r0, F0 = start
    z0 = .5*exp(-N0)
    U0 = m*z0**4
    rho0 = density(phi0, v0, F0, r0)
    H0 = sqrt(rho0*(2+rho0)+U0-z0**2)
    assert abs(H0-original_H) < 2.e-10
    initial = [0., phi0, v0, F0, r0, U0]
    if not constrained:
        initial.append(H0)

    def unpack(y):
        n, phi, v, force, r, U = y[:6]
        z = z0*exp(-n)
        if constrained:
            r, U = r*exp(-4*n), U*exp(-4*n)
        rho = density(phi, v, force, r)
        H = sqrt(rho*(2+rho)+U-z*z) if constrained else y[-1]
        return n, phi, v, force, r, U, z, rho, H

    def rhs(t, y):
        n, phi, v, force, r, U, z, rho, H = unpack(y)
        J = loss(eps, cutoff, r)
        P = ratio*J
        b = tanh(phi/WIDTH)
        dv = force - (3*H+DRAG)*v - 2*D*b*(1-b*b)/WIDTH
        dF = -(force+GAMMA*v)/TAU
        dr = heating(v, force)-J
        if constrained:
            # Evolve a^4 r and a^4 U using the positive constraint root.
            a4 = exp(4*n)
            return H, v, dv, dF, a4*dr, a4*2*(1+rho-H*ratio)*J
        dU = -4*H*U+2*(1+rho)*J-2*H*P
        dH = z*z-2*U-(1+rho)*(3*v*v+4*r)-P
        return H, v, dv, dF, dr-4*H*r, dU, dH

    def cut(t, y):
        return unpack(y)[-1]-.01

    cut.terminal, cut.direction = True, -1
    sol = solve_ivp(rhs, (START, 360.), initial, events=cut, max_step=.12,
                    method='LSODA' if constrained else 'Radau', rtol=1.e-11, atol=2.e-16)
    assert sol.status == 1, sol.message
    error = 0.
    for point in sol.y.T:
        n, _, _, _, r, U, z, rho, H = unpack(point)
        E = H*H+z*z
        assert r > 0 and U >= 0 and H > 0 and 1+rho-H*ratio > 0
        error = max(error, abs(E-rho*(2+rho)-U)/E)
    assert error < 2.e-9 and abs(H-.01) < 1.e-12
    return (sol.t[-1], n, exp(4*n)*r/r0, U/E, 2*r/E, error)


def fixed(trajectory, end, eps, cutoff):
    # Same open channel evaluated on the old trajectory, including heating.
    Na, _, _, _, _, _, ra, _ = trajectory(START)

    def rhs(t, y):
        n, _, _, _, _, v, _, force = trajectory(t)
        factor = exp(4*(n-Na))/ra
        return [factor*(heating(v, force)-loss(eps, cutoff, y[0]/factor))]

    sol = solve_ivp(rhs, (START, end), [1.], method='DOP853',
                    rtol=2.e-11, atol=2.e-14, max_step=.2)
    assert sol.success
    return sol.y[0, -1]


def check():
    track = []
    _, status, error, events = run(TAU, tight=True, method='Radau', track=track)
    assert status == 'slow' and error < 1.e-9 and events['rad'][0] < START
    trajectory = track[-1]
    start = trajectory(START)
    oldcut = events['cut']
    print('opening', start)
    print('eps cutoff ratio t_cut N_gain u U/E 2r/E residual fixed_u entropy_ratio C_ratio')
    for eps, cutoff, ratio in CASES:
        direct = solve(start, eps, cutoff, ratio, False)
        alt = solve(start, eps, cutoff, ratio, True)
        for a, b in zip(direct[:-1], alt[:-1], strict=True):
            assert isclose(a, b, rel_tol=4.e-8, abs_tol=1.e-12), (a, b)
        old = fixed(trajectory, oldcut[0], eps, cutoff)
        if eps == 0.:
            baseline = direct[2]
            assert isclose(baseline, old, rel_tol=1.e-9)
            assert abs(oldcut[0]-direct[0]) < 2.e-5
            assert abs(oldcut[1]-start[0]-direct[1]) < 1.e-6
        if eps == 1.:
            assert isclose(old, .001847807 if cutoff == inf else .3948448, rel_tol=1.e-6)
        relative = direct[2]/baseline
        print(' '.join(f'{x:.10g}' for x in (eps, cutoff, ratio, *direct, old,
                                             relative**.75, relative**.25)), flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
