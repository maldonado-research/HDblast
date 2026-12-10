"""Rebuild two calibrated trajectories on common outgoing null cuts."""
import argparse
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


HOLDOUT = 'HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json'
HANDOFF = 'HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json'
CORE = 'HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json'


def load(path):
    return json.loads(path.read_text())


def first_ray(outer, inner):
    """Integrate the vacuum static and receiver clocks from a simultaneous static slice."""
    def lapse(r):
        return 1 + r**2 - outer**2/r**2
    delay = quad(lambda r: 1/lapse(r), inner, outer)[0]

    def elapsed(t):
        a = sqrt(outer**2 - t*t)
        return a/(a*a-t)

    tau = brentq(lambda t: quad(elapsed, 0, t)[0]-delay, 0., .1, xtol=5e-16)
    a = sqrt(outer**2-tau*tau)
    return tau, a, -tau/a**2


def trajectory(energy0, omega, couplings, angle, tight):
    a0, radiation_share, emitted_share = 4.7, .02, .5
    r0 = .999*a0
    mu0 = a0**2
    end_s = 4*pi/omega
    beta0 = mu0/(4*energy0) + energy0/r0**2
    v0 = sqrt(beta0**2-1-r0**2)
    bs0 = beta0+v0-2*energy0/r0**2
    tau1, a1, h1 = first_ray(a0, r0)
    freqs = np.array([omega, 4*omega])
    gvec = np.array(couplings)
    initial = [0., r0, bs0/energy0, tau1, a1, 1+h1, 0., 0., 0., 0., cos(angle), sin(angle), 0., 0.]

    def local(y, active):
        s, r, focusing, tau, a, w, vacuum, rad_constant = y[:8]
        modes = y[10:]
        energy = energy0*(1-emitted_share+emitted_share*(modes@modes))
        amplitude = float(gvec@modes[2:])
        power = energy0*emitted_share*amplitude**2 if active else 0.
        plus = energy*(focusing+2/r**2)
        minus = (1+r*r)/plus
        beta, v = .5*(plus+minus), .5*(plus-minus)
        mu = 4*energy*(beta-energy/r**2)
        bs, bw = energy*focusing, a*w
        radiation = rad_constant/a**4
        density = vacuum+radiation
        h = w-1-density
        flux = 2*power*(bs/bw)**2/a**3
        return energy, amplitude, power, minus, v, mu, bs, bw, radiation, h, flux

    def rhs(u, y, active):
        s, r, focusing, tau, a, w = y[:6]
        energy, amplitude, power, minus, v, mu, bs, bw, radiation, h, flux = local(y, active)
        modes = y[10:]
        oscillator = np.r_[freqs*modes[2:], -freqs*modes[:2]-.5*gvec*amplitude] if active else np.zeros(4)
        return np.r_[bs, bs*v, bs*(-r/energy-2*minus/r**3), bw, bw*a*h,
                     bw*(1/a**2-2*mu/a**4-4*w*radiation), bw*(1-radiation_share)*flux,
                     bw*a**4*radiation_share*flux, 4*power*bs**2, bw*a**3*flux, bs*oscillator]

    def cutoff(u, y):
        return y[0]-end_s

    def turn(u, y):
        return local(y, False)[9]

    def contact(u, y):
        return y[4]-y[1]

    def exterior(u, y):
        return min(y[2], y[5])-1e-6

    cutoff.direction = turn.direction = 1
    contact.direction = exterior.direction = -1
    for event in (cutoff, turn, contact, exterior):
        event.terminal = True
    precision = dict(method='DOP853', dense_output=True,
                     rtol=1e-13 if tight else 4e-12, atol=2e-15 if tight else 8e-14)
    pulse = solve_ivp(rhs, (0., .1), initial, args=(True,), **precision,
                      events=adapt((cutoff, contact, exterior)), max_step=.000015 if tight else .00004)
    if not pulse.success or not len(pulse.t_events[0]):
        raise ArithmeticError('No regular communicating end of emission')
    u2, tail = pulse.t[-1], pulse.y[:, -1]
    after = solve_ivp(rhs, (u2, 2.), tail, args=(False,), **precision,
                      events=adapt((turn, contact, exterior)), max_step=.007 if tight else .02)
    if not after.success or not len(after.t_events[0]):
        raise ArithmeticError('No regular contracting-to-expanding crossing')
    at_bounce = after.y[:, -1]
    mu = local(tail, False)[5]
    mass_error = constraint_error = 0.
    min_gap = min_lapse = float('inf')
    for segment, active in ((pulse,True), (after,False)):
        for y in segment.sol(np.linspace(segment.t[0], segment.t[-1], 801)).T:
            r, a, vacuum, c, loss = y[1], y[4], y[6], y[7], y[8]
            _, _, _, _, _, m, _, _, rad, h, _ = local(y, active)
            density = vacuum+rad
            mass_error = max(mass_error, abs(mu0-m-loss))
            constraint_error = max(constraint_error, abs(a**4*(h*h+1/a**2-density*(2+density))-m))
            min_gap = min(min_gap,a-r)
            min_lapse = min(min_lapse,1+r*r-m/r**2,1+a*a-m/a**2)
    ab = at_bounce[4]
    vacuum, rad = at_bounce[6], at_bounce[7]/ab**4
    slope = 1/ab**2-2*mu/ab**4-4*(1+vacuum+rad)*rad
    if max(mass_error, constraint_error)>2e-8 or min(min_gap,min_lapse,slope)<=0:
        raise ArithmeticError('Junction, mass loss, exterior, separation, or expanding-branch check failed')
    return dict(source_speed_initial=v0, front_receiver_time=tau1, tail_receiver_time=tail[3],
                tail_source_speed=local(tail,False)[4], tail_mu=mu, tail_vacuum=tail[6],
                tail_radiation=tail[7]/tail[4]**4, tail_received=tail[9],
                bounce_receiver_time=at_bounce[3], bounce_radius=ab, bounce_H_slope=slope,
                bounce_source_radius=at_bounce[1], min_sampled_gap=min_gap, min_sampled_lapse=min_lapse,
                max_source_mass_error=mass_error, max_receiver_mass_error=constraint_error)


def adapt(events):
    """SciPy passes the active-phase flag to every event as well as the RHS."""
    wrapped = []
    for event in events:
        def call(u, y, active, fn=event):
            return fn(u, y)
        call.terminal, call.direction = event.terminal, event.direction
        wrapped.append(call)
    return wrapped


def calculate(research):
    handoff = load(research/HANDOFF)
    omega = load(research/CORE)['omega_high1']
    rows = [r for r in load(research/HOLDOUT)['rows'] if r['grid']=='oct_mesh' and r['status']=='upper_radius_limit']
    if sorted(r['case'] for r in rows)!=['center','half_positive']:
        raise ValueError('Missing archived preparations')
    out = {}
    for row in rows:
        energy = row['U0']
        if energy!=handoff['retained_energy_unit']:
            raise ValueError('Inconsistent source energy normalization')
        inputs = (energy, omega, handoff['high_native_couplings'], row['angle_radians'])
        coarse, fine = (trajectory(*inputs, tight) for tight in (False, True))
        difference = max(abs(v-coarse[k]) for k,v in fine.items())
        if difference>3e-8:
            raise ArithmeticError('Null-clock refinement failed')
        out[row['case']] = dict(fine, max_refinement_difference=difference)
    return out


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    result = calculate(args.research)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
