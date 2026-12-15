"""Cartesian crossing replay with SciPy DOP853 and independent momentum quadrature."""
from dataclasses import dataclass
from math import cos, exp, pi, sin, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import logsumexp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'HDBLAST_BRANCHING_20261215'))
from cartesian import BATH, NU, POWER, key, read, reconstruct

MPL = 2.435e18


@dataclass(frozen=True)
class Crossing:
    sigma: float
    U: float
    a: float
    hidden: float
    mass: float

    def fields(self):
        y = sqrt(self.U**2+self.hidden)
        return dict(mass_GeV=self.mass, sigma_star=self.sigma, x_star=self.a,
                    U_star=self.U, y_star=y, hidden=self.hidden,
                    delta_instant=NU*self.hidden/self.U**2)

    def bounds(self):
        y = sqrt(self.U**2+self.hidden)
        lower = y/(1+1.5*pi*y)
        duration, _ = quad(lambda angle: 1/(1+3*lower*sin(angle)*cos(angle)), 0, pi/2)
        chord = pi/2-1.5*lower/(1+1.5*lower)

        def floor(time):
            return NU*self.hidden/(self.U**2*(1+1.5*y*time)**(2/3))

        return dict(duration_max_from_star=duration, turn_delta_min_from_star=floor(duration),
                    chord_delta_min_from_star=floor(chord))


def until(rhs, initial, component, atol=1e-15):
    def event(_, y):
        return y[component]

    event.terminal = True
    event.direction = -1
    sol = solve_ivp(rhs, (0, 4), initial, method='DOP853', rtol=2e-12,
                    atol=atol, events=event)
    if sol.status != 1:
        raise ValueError(('Missing first event', component, sol.message))
    return sol.t[-1], sol.y[:, -1]


def crossings():
    matches = read(POWER/'match.csv')+read(POWER/'retimed.csv')
    rows = read(BATH/'remap.csv')+read(BATH/'variation.csv')
    results = {}
    for row in rows:
        k = key(row)
        shell, = [s for s in matches if s['m'] == .02 and s['n'] == 7 and key(s)[:3] == k[:3]]
        # Obtain initial data from the old curvature and shell radius.
        e = reconstruct(row, shell)

        def rhs(_, y):
            z, u, a = y
            H = sqrt(z*z+u*u+e.W/a**4)
            return -u, z-3*H*u, H*a

        sigma, (_, u, a) = until(rhs, [e.Z, e.U, 1.], 0)
        mass = .02*1.973269804e-16/row['L_m']
        results[k] = Crossing(sigma, u, a, e.W/a**4, mass)
    if len(rows) != 45 or len(results) != 45:
        raise ValueError('Unexpected history count')
    return results


def turn(cross, species, rate, panels, delay=0, follow=False):
    # Composite Simpson in r = sqrt(kappa), dropping the zero-weight r=0
    # endpoint to avoid evaluating z/omega at the massless origin.
    if panels % 2:
        raise ValueError('Even panel count required')
    dr = 2/panels
    r = dr*np.arange(1, panels+1)
    k = r*r
    coeff = np.full(panels, 2.)
    coeff[::2], coeff[-1] = 4., 1.
    weights = dr/3*coeff*2*r**5*np.exp(-pi*r**4)
    if max(abs(4*pi*weights.sum()-1), abs(2*pi**2*np.dot(weights, k)-1)) > 1e-10:
        raise ValueError('Momentum normalization')
    h = sqrt(8*pi*.01/species)
    mu = h*sqrt(6)*MPL/cross.mass
    K = sqrt(mu*cross.U)
    A = 4*species*(h*cross.U)**2/pi**2
    W = cross.hidden
    # At zero use the exact massless integral. At a delayed matching surface
    # propagate the unforced field first and debit the full particle energy.
    s0, u0, a0 = 0., cross.U, 1.
    debit = 2*species*h*h/pi**4
    if delay:
        def free(_, y):
            s, u, a = y
            H = sqrt(s*s+u*u+W/a**4)
            return u, -s-3*H*u, H*a

        sol = solve_ivp(free, (0, delay/K), [s0, u0, a0], method='DOP853',
                        rtol=2e-12, atol=1e-16)
        if not sol.success:
            raise ValueError(sol.message)
        s0, u0, a0 = sol.y[:, -1]
        debit = A*np.dot(weights, np.hypot(k/a0, mu*s0/K))/(a0**3*u0**2)
    post = u0*sqrt(1-debit)
    trace0 = a0**4*(u0*u0+s0*s0)+W

    def rhs(_, state):
        s, u, a, v, trace = state[:5]
        z = mu*s/K
        omega = np.hypot(k/a, z)
        # Evolve optical depths so a rapid loss causes no explicit stiffness.
        live = weights*np.exp(-state[5:])
        energy = A*np.dot(live, omega)/a**3
        slope = A*np.dot(live, z/omega)/a**3
        H = sqrt(s*s+u*u+energy+(W+v)/a**4)
        heat = rate*a*K*z*z*A*live.sum()
        work = H*a**4*(4*s*s-2*u*u+z*slope)
        return np.r_[[u, -s-3*H*u-mu*slope/(2*K), H*a, heat, work], rate*K*z*z/omega]

    initial = np.r_[[s0, post, a0, 0, trace0], np.zeros(panels)]
    sigma, state = until(rhs, initial, 1, atol=1e-16)
    sigma += delay/K
    s, u, a, v, trace = state[:5]
    z = mu*s/K
    omega = np.hypot(k/a, z)
    live = weights*np.exp(-state[5:])
    particles = A*np.dot(live, omega)/a**3
    total = a**4*(u*u+s*s+particles)+W+v
    error = abs(total/trace-1)

    energy = total-W
    fields = dict(K=K, sigma_turn=sigma, a_turn=a, S_turn=s, y_turn=sqrt(total)/a**2,
                  V_turn=v, rho_f=particles, delta_flash=NU*W/energy,
                  visible_fraction=v/energy, gas_fraction=a**4*particles/energy,
                  scalar_fraction=a**4*(s*s+u*u)/energy)
    if delay:
        fields['kinetic_debit'] = debit
    limits = cross.bounds()
    if (sigma > limits['duration_max_from_star'] or
            fields['delta_flash'] < limits['turn_delta_min_from_star'] or
            energy/a > cross.U**2*(1+1e-9)):
        raise ValueError('Violated first-turn bound')
    if follow:
        # Return to the massless surface before any second production event.
        elapsed, endpoint = until(rhs, state, 0, atol=1e-16)
        s, u, a, v, trace = endpoint[:5]
        if u >= 0 or abs(s) > 1e-12:
            raise ValueError('Missing inward crossing')
        log_rho = np.log(A/a**4)+logsumexp(np.log(weights*k)-endpoint[5:])
        r = np.exp(log_rho-2*np.log(-u))
        total = a**4*u*u*(1+r)+W+v
        error = max(error, abs(total/trace-1))
        fields = dict(sigma_return=sigma+elapsed, a_return=a, U_return=u,
                      V_return=v, r=r)
    return fields, error


def later(cross, turn):
    # Keep early visible energy locked in radiation. Solve for the earliest
    # possible target crossing, then integrate proper time in log scale factor.
    a, v = turn['a_turn'], turn['V_turn']
    W = (cross.hidden+v)/a**4
    remaining = turn['y_turn']**2-W
    A = remaining/(1-1.5*turn['y_turn'])

    def residual(n):
        return NU*cross.hidden/(v+a**4*A*exp(n))-.10

    n = 0 if residual(0) <= 0 else brentq(residual, 0, 30, xtol=1e-14)
    wait, _ = quad(lambda u: 1/sqrt(A*exp(-3*u)+W*exp(-4*u)), 0, n)
    return dict(remaining=remaining, radiation=W, envelope=A, expansion_min=exp(n),
                duration_min=wait, sigma_min=cross.sigma+turn['sigma_turn']+wait,
                periodic_loss_ceiling=1/max(1., wait/(2*pi)))


def compare(label, actual, expected, tol):
    # Use an absolute floor only for exponentially depleted particle terms.
    largest = 0.
    for field, value in actual.items():
        floor = 1e-7 if field in ('gas_fraction', 'rho_f') else 0.
        target = expected[field]
        err = abs(value-target)/max(abs(target), floor) if target or floor else abs(value)
        if not err <= tol:
            raise ValueError((label, field, value, target, err))
        largest = max(largest, err)
    return largest


def main():
    data = crossings()
    table = read(HERE/'crossings.csv')
    if len(table) != len(data) or set(map(key, table)) != set(data):
        raise ValueError('Crossing keys')
    err = max(compare(key(r), data[key(r)].fields(), r, 1e-9) for r in table)
    print(f'Checked {len(data)} crossings, maximum relative error {err:.3g} (limit 1e-9)')
    bounds = read(HERE/'bound.csv')
    if len(bounds) != len(data) or set(map(key, bounds)) != set(data):
        raise ValueError('Bound keys')
    err = max(compare(key(r), data[key(r)].bounds(), r, 1e-9) for r in bounds)
    print(f'Checked {len(data)} angular bounds, maximum relative error {err:.3g} (limit 1e-9)')
    immediate = read(HERE/'turns.csv')+read(HERE/'species.csv')
    rows = immediate+read(HERE/'matching.csv')
    turns = {(key(r), r['N'], r['lam'], r.get('delay', 0)): r for r in rows}
    if len(turns) != len(rows):
        raise ValueError('Duplicate turn keys')
    late_rows = read(HERE/'later.csv')
    timing = {(key(r), r['N'], r['lam']): r for r in late_rows}
    if len(timing) != 1080 or len(late_rows) != 1080 or len(immediate) != 1080:
        raise ValueError('Timing row count')
    # Check all published timing bounds from saved turn data, and below
    # also compare a subset with fully independent kinetic trajectories.
    archived = 0.
    for row in immediate:
        label = key(row), row['N'], row['lam']
        limits = later(data[key(row)], row)
        archived = max(archived, compare(label, limits, timing[label], 1e-9))
    print(f'Checked 1080 saved turns for timing, max relative error {archived:.3g} (limit 1e-9)')
    returned = read(HERE/'return.csv')
    surface = {(key(r), r['N'], r['lam']): r for r in returned}
    if len(surface) != len(returned):
        raise ValueError('Duplicate return keys')
    trace = grid = kinetic = timing_error = return_error = 0.
    for q in (round(1/3, 10), .6):
        k = ('0-16384', 1, .3, q)
        label = (k, 1, 1e-4)
        coarse, ec = turn(data[k], 1, 1e-4, 128, follow=True)
        fine, ef = turn(data[k], 1, 1e-4, 256, follow=True)
        trace = max(trace, ec, ef)
        grid = max(grid, compare(label, coarse, fine, 1e-8))
        return_error = max(return_error, compare(label, fine, surface[label], 1e-6))
        for n in (1, 30, 160):
            for rate in (0., 1e-5, 1e-4, 3e-4, 1e-3, 1e-2):
                for delay in (0, 3, 6, 12):
                    label = (k, n, rate, delay)
                    coarse, ec = turn(data[k], n, rate, 128, delay)
                    fine, ef = turn(data[k], n, rate, 256, delay)
                    trace = max(trace, ec, ef)
                    grid = max(grid, compare(label, coarse, fine, 1e-8))
                    kinetic = max(kinetic, compare(label, fine, turns[label], 1e-7))
                    if not delay:
                        limits = later(data[k], fine)
                        diff = compare(label, limits, timing[label[:3]], 1e-7)
                        timing_error = max(timing_error, diff)
    if trace > 1e-9:
        raise ValueError('Energy identity')
    print(f'Checked 36 turns and 108 delayed starts, max scaled error {kinetic:.3g} (limit 1e-7)')
    print(f'Checked 36 timing bounds, max relative error {timing_error:.3g} (limit 1e-7)')
    print(f'Checked 2 inward returns, max relative error {return_error:.3g} (limit 1e-6)')
    print(f'Simpson refinement {grid:.3g} (limit 1e-8), trace {trace:.3g} (limit 1e-9)')


if __name__ == '__main__':
    main()
