"""Thermal power through the directional junction on a prescribed wall history."""
import csv
import sys
from math import exp, expm1, inf, isclose, pi, sqrt
from pathlib import Path

from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import zeta

RESEARCH = Path(__file__).resolve().parent.parent
COUPLING = RESEARCH / 'HDBLAST_COUPLING_20270101'
STATE = RESEARCH / 'HDBLAST_STATE_TEST_20270101'
sys.path.insert(0, str(COUPLING))
from wall import DRAG, GAMMA, run

TAU, X, G, START = .00343, 2., 106.75, 228.
B = 15*zeta(5)/(pi**5*G)
BAND = 1/TAU  # illustrative extra filter on the direct bath path


def row(file):
    with file.open(newline='') as stream:
        entry, = (r for r in csv.DictReader(stream)
                  if float(r['tau']) == TAU and float(r['X']) == X)
    return {k: float(v) for k, v in entry.items()}


def fraction(y):
    if y == inf:
        return 1.
    return quad(lambda x: x**4/expm1(x), 0, y, epsabs=1.e-13,
                epsrel=2.e-12)[0]/(24*zeta(5))


def check_phase_space():
    # Half-space flux from the angular moment and radial Bose integral.
    angular = 4*pi*quad(lambda u: u*sqrt(1-u*u), 0, 1)[0]
    assert isclose(angular, 4*pi/3, rel_tol=1.e-11)
    pressure = 4*pi*quad(lambda u: u**2*sqrt(1-u*u), 0, 1)[0]
    assert isclose(pressure/angular, 3*pi/16, rel_tol=1.e-10)
    assert isclose(fraction(90), 1., rel_tol=1.e-12)
    single = quad(lambda x: x/expm1(x), 0, 90)[0]/(2*pi)
    assert isclose(single, pi/12, rel_tol=1.e-12)
    # Count transverse channels instead, then integrate their line power.
    for y in (1., 3., 15.):
        def integrand(p):
            return p*p*quad(lambda x: x/expm1(x), p, y)[0]
        flux = quad(integrand, 0, y)[0]/(4*pi**3)
        assert isclose(flux, 2*zeta(5)/pi**3*fraction(y), rel_tol=2.e-11)


def point(label, H, TL, R):
    line = 5/(16*pi**3*G*R**3*TL**2*H)
    ratio = B*TL/H
    print(f'{label}  H={H:.9g}  TL={TL:.9g}  R={R:.9g}  '
          f'line={line:.9g}  open={ratio:.9g}  band={ratio*fraction(BAND/TL):.9g}')


def trial(method):
    fit = row(STATE/'state.csv')
    ell = fit['ell']
    C = row(COUPLING/'scales.csv')['C_Mpc']
    H = fit['pL']/X
    R = .05*C*sqrt(ell)/H
    point('pivot', H, H*fit['T_over_H'], R)
    segments = []
    _, status, err, out = run(TAU, tight=True, method=method, track=segments)
    assert err < 1.e-9 and status == 'slow'
    state = segments[-1]
    end, Nc, Hc, _, _, _, _, rc, *_ = out['cut']
    assert out['rad'][0] < START < end

    def temperature(r):
        return (180*r/(pi**2*G))**.25*sqrt(ell)

    point('cut', Hc, temperature(rc), 2*exp(Nc))
    Na, _, _, _, _, _, ra, _ = state(START)
    Ta = temperature(ra)

    def adiabatic(t):
        return Ta*exp(Na-state(t)[0])

    def heating(t):
        N, _, _, _, _, v, _, F = state(t)
        return exp(4*(N-Na))*(F**2/GAMMA+DRAG*v**2)/ra

    exposure = B*quad(adiabatic, START, end, epsrel=1.e-11)[0]
    added = quad(heating, START, end, epsabs=1.e-15)[0]
    assert 0 < added < 2.e-9
    print(f'{method}  TaL={Ta:.9g}  exposure={exposure:.9g}  extra={added:.9g}')

    def retained(eps, cutoff, direct=False):
        # Evolve either normalized comoving energy or its inverse fourth root.
        def rhs(t, y):
            temp = adiabatic(t)
            z = y[0]**(-.25) if direct else y[0]
            dz = eps*B*temp*fraction(cutoff*z/temp)
            if direct:
                return [heating(t)-4*dz/z**5]
            return [dz]

        result = solve_ivp(rhs, (START, end), [1.], rtol=3.e-11, atol=1.e-14,
                           method='Radau' if direct else 'DOP853',
                           max_step=.2 if direct else 2.)
        assert result.success and min(result.y[0]) > 0
        final = result.y[0, -1]
        return final if direct else final**(-4)

    summary = [exposure]
    for cutoff in (inf, BAND):
        left = retained(1., cutoff)
        heated = retained(1., cutoff, direct=True)
        assert -2.e-11 <= heated-left <= added+2.e-11
        limit = brentq(lambda eps: retained(eps, cutoff)-.99, 0., 1.)
        if cutoff == inf:
            assert isclose(left, (1+exposure)**-4, rel_tol=1.e-10)
            assert isclose(limit, (.99**(-.25)-1)/exposure, rel_tol=1.e-8)
        print(f'cutoff={cutoff:.8g}  retained={left:.9g}  with_heat={heated:.9g}'
              f'  entropy={left**.75:.9g}  eps99={limit:.9g}')
        summary.extend([left, limit])
    return summary


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check_phase_space()
    first = trial('LSODA')
    second = trial('Radau')
    for x, y in zip(first, second, strict=True):
        assert isclose(x, y, rel_tol=1.e-6)
