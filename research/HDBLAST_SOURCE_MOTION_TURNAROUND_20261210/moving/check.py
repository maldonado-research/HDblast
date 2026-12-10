"""Evolve a moving timelike emitter, a two-component receiver, and a prescribed energy exchange."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


A0 = 2.0
R0 = 1.9979
V0 = 3.0
MU0 = 4.0
FRACTION = 0.9
T = 0.0002
WIDTH = 0.05
NAMES = ('R', 'v', 'mass', 'a', 'H', 'vacuum', 'radiation', 'tau', 'deposited')
R, V, MASS, A, H, VAC, RAD, TAU, DEP = range(len(NAMES))


def lapse(r, mass):
    return 1 + r*r - mass/r**2


def beta_profile(x):
    x = min(1., max(0., x))
    u = min(x, 1-x)
    tail = u**4*(35+u*(-84+u*(70-20*u)))
    return (tail if x <= .5 else 1-tail), 140*x**3*(1-x)**3


def first_light():
    distance = quad(lambda r: 1/lapse(r, MU0), R0, A0, epsabs=1e-15)[0]
    def null_time(tau):
        return quad(lambda t: math.sqrt(A0*A0-t*t)/(A0*A0-t*t-t),
                    0., tau, epsabs=1e-15)[0]
    tau = brentq(lambda t: null_time(t)-distance, 0, .01, xtol=1e-16)
    a = math.sqrt(A0*A0-tau*tau)
    return tau, a, -tau/a**2


def source_energy():
    beta_i = math.sqrt(1 + R0*R0 + V0*V0)
    beta_o = math.sqrt(lapse(R0, MU0) + V0*V0)
    return MU0/(2*(beta_i+beta_o))


def clocks(y, rest):
    r, v, mu, a, h, vacuum, radiation = y[:7]
    beta_i = np.sqrt(1+r*r+v*v)
    beta_o = beta_i - 2*rest/r**2
    # Rationalize the sum for an inward-moving source in the static exterior.
    bs = np.where(v >= 0, beta_o+v, lapse(r, mu)/(beta_o-v))
    bw = a*(1+vacuum+radiation+h)
    return beta_i, beta_o, bs/bw


def derivatives(y, rest, power, eta, exchange):
    """Receiver-proper-time derivatives along common outgoing radial null cuts."""
    r, v, mass, a, h, vacuum, radiation = y[:7]
    beta_i, beta_o, g = clocks(y, rest)
    bs = beta_o + v
    flux = 2*power*g**2/a**3
    total = vacuum+radiation
    return np.array([g*v, g*(-r-2*rest*beta_i/r**3-beta_i*power/rest),
                     -4*power*bs*g, a*h,
                     1/a**2-4*(1+total)*radiation-2*mass/a**4-flux,
                     eta*flux-exchange, -4*h*radiation+(1-eta)*flux+exchange,
                     1., a**3*flux])


def limits(y, rest):
    r, v, mu, a, h, vacuum, radiation = y[:7]
    beta_i, beta_o, g = clocks(y, rest)
    total = vacuum+radiation
    return dict(least_gap=float(np.min(a-r)),
                least_source_lapse=float(np.min(lapse(r, mu))),
                least_wall_lapse=float(np.min(lapse(a, mu))),
                least_source_beta=float(np.min(beta_o)),
                least_clock_ratio=float(np.min(g)),
                max_source_constraint_error=float(np.max(np.abs(mu-4*rest*(beta_i-rest/r**2)))),
                max_wall_constraint_error=float(np.max(np.abs(mu-a**4*(h**2+1/a**2-total*(2+total))))))


def record(y):
    return {key: float(value) for key, value in zip(NAMES, y)}


def integrate(rhs, times, y, max_step, rtol, events=None):
    sol = solve_ivp(rhs, times, y, dense_output=True, method='DOP853',
                    max_step=max_step, rtol=rtol, atol=rtol*.005, events=events)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol


def drive(eta, duration=T, fine=False, decay_rate=0.):
    energy = source_energy()
    tau, a, h = first_light()
    start = np.array([R0, V0, MU0, a, h, 0, 0, tau, 0])
    def rhs(z, y):
        cdf, pdf = beta_profile(z)
        rest = energy*(1-FRACTION*cdf)
        power = energy*FRACTION*pdf/duration
        g = clocks(y, rest)[2]
        return derivatives(y, rest, power, eta, decay_rate*y[VAC])*(duration/g)
    sol = integrate(rhs, (0, 1), start, 1/(120 if fine else 48), 2e-13 if fine else 5e-12)
    x = np.linspace(0, 1, 257)
    rest = np.array([energy*(1-FRACTION*beta_profile(z)[0]) for z in x])
    diag = limits(sol.sol(x), rest)
    def work_rate(z):
        state = sol.sol(z)
        cdf, unused = beta_profile(z)
        current_rest = energy*(1-FRACTION*cdf)
        pressure = state[RAD]/3-state[VAC]
        return -3*state[A]**3*state[H]*pressure*duration/clocks(state, current_rest)[2]
    work = quad(work_rate, 0, 1, epsabs=2e-13)[0]
    end = sol.y[:, -1]
    diag['max_energy_ledger_error'] = abs(end[A]**3*(end[RAD]+end[VAC])-end[DEP]-work)
    return end, diag


def turning_test(y):
    """Test the post-emission Friedmann equation on its radially accessible exterior."""
    a, vacuum, radiation = y[A], y[VAC], y[RAD]
    mu = y[MASS]
    outer = a*a
    inner = 2*mu/(1+math.sqrt(1+4*mu))
    c = radiation*a**4
    coefficient = vacuum*(2+vacuum)
    constant = mu+2*(1+vacuum)*c
    def potential(x):
        return coefficient*x*x - x + constant + c*c/(x*x)
    def derivative(x):
        return 2*coefficient*x - 1 - 2*c*c/x**3
    if derivative(outer) <= 0:
        minimum = outer
    elif derivative(inner) >= 0:
        minimum = inner
    else:
        minimum = brentq(derivative, inner, outer, xtol=5e-15)
    value = potential(minimum)
    root = None
    if value < 0 and minimum < outer:
        root = math.sqrt(brentq(potential, minimum, outer, xtol=5e-15))
    return dict(least_potential=value, minimum_radius=math.sqrt(minimum), turning_radius=root)


def event(index, value, direction):
    def crossing(t, y):
        return y[index] - value
    crossing.terminal = True
    crossing.direction = direction
    return crossing


def coast(y, fine, finish, direction, value, exchange=None, width=None):
    rest = source_energy()*(1-FRACTION)
    tau0 = y[TAU]
    def rhs(t, state):
        return derivatives(state, rest, 0., 0., 0. if exchange is None else exchange(t))
    stepsize = .002 if fine else .01
    dest = tau0 + (12 if width is None else width)
    events = None if finish is None else event(finish, value, direction)
    sol = integrate(rhs, (tau0, dest), y, min(stepsize, (dest-tau0)/12),
                    2e-13 if fine else 5e-12, events)
    if events is not None and not len(sol.t_events[0]):
        raise ArithmeticError('Expected receiver event did not occur')
    points = np.unique(np.concatenate((sol.t, np.linspace(tau0,sol.t[-1],257))))
    end = sol.y[:, -1]
    diag = limits(sol.sol(points), rest)
    budget = 0. if exchange is None else quad(lambda t: sol.sol(t)[A]**4*exchange(t),
                                               tau0, sol.t[-1], epsabs=2e-13)[0]
    diag['max_comoving_radiation_error'] = abs(end[A]**4*end[RAD]-y[A]**4*y[RAD]-budget)
    return end, diag


def trajectory(eta, fine):
    y, data = drive(eta, fine=fine)
    results = dict(tail=record(y), pulse_checks=data, post_tail=turning_test(y))
    if results['post_tail']['turning_radius'] is None:
        return results
    y, diag = coast(y, fine, H, 1, 0.)
    results['bounce'] = record(y)
    results['to_bounce_checks'] = diag
    total = y[RAD] + y[VAC]
    results['bounce_Hdot'] = 1/y[A]**2-4*(1+total)*y[RAD]-2*y[MASS]/y[A]**4
    y, diag = coast(y, fine, A, 1, A0)
    results['outward_return'] = record(y)
    results['to_return_checks'] = diag
    if eta != .8:
        return results
    # A prescribed energy exchange inside the shell, activated by its first outward return.
    tau0 = y[TAU]
    vacuum0 = y[VAC]
    def exchange(tau):
        return vacuum0*beta_profile((tau-tau0)/WIDTH)[1]/WIDTH
    y, diag = coast(y, fine, None, 0, None, exchange=exchange, width=WIDTH)
    results['release_end'] = record(y)
    results['release_checks'] = diag
    results['release_residual_vacuum'] = float(abs(y[VAC]))
    # The fixed exchange law exhausts the stored component exactly in the continuum.
    y[VAC] = 0
    c = y[RAD]*y[A]**4
    constant = y[MASS] + 2*c
    analytic_max = brentq(lambda a: a*a - constant - c*c/a**4, y[A], 10.)
    y, diag = coast(y, fine, H, -1, 0.)
    results['maximum'] = record(y)
    results['radiation_epoch_checks'] = diag
    results['predicted_maximum_radius'] = analytic_max
    results['local_linear_share_of_radiation_like_terms'] = float(2*c/(2*c+y[MASS]))
    return results


def assemble():
    tau1, a1, h1 = first_light()
    cases = {str(eta): trajectory(eta, False) for eta in (0., .7, .75, .8, 1.)}
    refined = {key: trajectory(float(key), True) for key in cases}
    max_diffs = {}
    for key, data in cases.items():
        comparisons = [abs(value-refined[key][stage][name])
                       for stage in ('tail','bounce','outward_return','release_end','maximum') if stage in data
                       for name, value in data[stage].items()]
        max_diffs[key] = max(comparisons)
        for name, diag in data.items():
            if name.endswith('checks'):
                if min(diag[k] for k in diag if k.startswith('least_')) <= 0:
                    raise ArithmeticError(f'Exterior condition failed at {key} {name}')
                if max(diag[k] for k in diag if k.startswith('max_')) > 1e-8:
                    raise ArithmeticError(f'Junction constraint failed at {key} {name}')
        if 'bounce' in data:
            if data['bounce_Hdot'] <= 0 or abs(data['bounce']['a']-data['post_tail']['turning_radius'])>1e-8:
                raise ArithmeticError(f'Bounce invariant failed at {key}')
    def threshold(eta):
        return turning_test(drive(eta)[0])['least_potential']
    critical = brentq(threshold, .7, .75, xtol=3e-14)
    if max(max_diffs.values())>1e-8 or cases['0.8']['release_residual_vacuum']>1e-10:
        raise ArithmeticError('Endpoint refinement or reservoir exhaustion failed')
    case = cases['0.8']
    if not (cases['0.0']['post_tail']['turning_radius'] is None and
            cases['0.7']['post_tail']['turning_radius'] is None and
            all(cases[key]['bounce']['tau'] > cases[key]['tail']['tau'] for key in ('0.75','0.8','1.0')) and
            case['maximum']['tau'] > case['release_end']['tau'] and case['release_end']['H'] > 0 and
            case['maximum']['a'] > case['release_end']['a'] and case['tail']['v'] < 0):
        raise ArithmeticError('The registered control or handoff sequence changed')
    if abs(case['predicted_maximum_radius']-case['maximum']['a'])>1e-8:
        raise ArithmeticError('Radiation turning point missed its analytic prediction')
    return dict(initial=dict(a=A0,R=R0,v=V0,mass=MU0,source_energy=source_energy(),emitted_fraction=FRACTION,
                             pulse_source_duration=T,release_receiver_duration=WIDTH),
                first_light=dict(tau=tau1,a=a1,H=h1),cases=cases,
                critical_fraction_in_bracket_0_70_to_0_75=critical, refinement_maximum_difference=max_diffs)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path(__file__).with_name('results.json'))
    args = parser.parse_args()
    args.output.write_text(json.dumps(assemble(),indent=2,sort_keys=True,allow_nan=False)+'\n')
