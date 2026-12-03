"""Resolve the two scalar fields across the narrow moving-minimum layer."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import expit

NPHASE = 256
MAX_ABS_H = 1.0  # Conditional envelope in inverse shell time, tested at entry.


def step(x):
    if x <= 0.:
        return 0.
    if x >= 1.:
        return 1.
    return float(expit(1. / (1. - x) - 1. / x))


def bump(x):
    return step(2*x) - step(2*x-1)


def bump_slope(x):
    def slope(y):
        if y <= 0 or y >= 1:
            return 0.
        z = 1/(1-y) - 1/y
        return expit(-abs(z))*expit(abs(z))*(1/y**2 + 1/(1-y)**2)
    return 2*(slope(2*x) - slope(2*x-1))


def transit_bounds(p, R, width, amp, abs_h=0.):
    """First-turn bootstrap with at most two full displacements of the minimum."""
    free_min_sq = p*p - 4*amp*(R+amp)
    if free_min_sq <= 0:
        raise ValueError("Energy bound does not certify monotone traversal")
    cap = 2*width/math.sqrt(free_min_sq)
    exponent = 3*abs_h*cap
    initial_norm = math.hypot(R, p)
    max_R = (R+2*amp)*math.exp(exponent)
    min_R = max(0., R-2*amp-exponent*max_R)
    min_p = math.sqrt((initial_norm*math.exp(-exponent))**2-max_R**2)
    if min_p <= width/cap:
        raise ValueError("Uniform transit time does not close the bootstrap")
    fields = dict(min_abs_velocity=min_p, max_duration=width/min_p,
                  max_relative_scale_change=math.expm1(abs_h*cap))
    if R > 0:
        fields.update(min_action_ratio=(min_R/R)**2*math.exp(-exponent),
                      max_action_ratio=(max_R/R)**2*math.exp(exponent))
    return fields


def phase_enclosure(p, R, mass, width, amp, h, phases):
    """Bound the entire exit phasor by a disk around a fixed-speed impulse."""
    certified = transit_bounds(p, R, width, amp, h)
    free_min = math.sqrt(p*p-4*amp*(R+amp))
    cap = 2*width/free_min
    eta = 3*h*cap
    length = mass*width
    max_R = (R+2*amp)*math.exp(eta)
    min_R = max(0.,R-2*amp-eta*max_R)
    max_p = math.sqrt((math.hypot(p,R)*math.exp(eta))**2-min_R**2)
    reciprocal_error = max(abs(1/certified['min_abs_velocity'] - 1/abs(p)),
                           abs(1/max_p - 1/abs(p)))
    n = 4096
    descending = np.linspace(1.,0.,n+1)
    b = np.array([bump(float(x)) for x in descending])
    mids = .5*(descending[1:]+descending[:-1])
    reference = -amp*np.sum(np.diff(b)*np.exp(1j*length*(1-mids)/abs(p)))
    quadrature_error = amp*length/(n*abs(p))
    error = amp*length*reciprocal_error + eta*max_R + quadrature_error

    def band(norm):
        low = np.maximum(0., norm-error)**2/R**2*math.exp(-eta)
        high = (norm+error)**2/R**2*math.exp(eta)
        return low, high

    central_amplitude = abs(reference)
    radial_low, _ = band(abs(R-central_amplitude))
    _, radial_high = band(R+central_amplitude)
    aligned_low, _ = band(R+central_amplitude)
    _, opposed_high = band(abs(R-central_amplitude))
    lo, hi = band(abs(R*np.exp(1j*phases)+reference))
    # Guaranteed sign intervals on the phase circle. No phase measure is assumed physical.
    scale = 2*R*central_amplitude
    up = ((R*math.exp(eta/2)+error)**2 - R**2-central_amplitude**2)/scale
    down = ((R*math.exp(-eta/2)-error)**2 - R**2-central_amplitude**2)/scale
    gain_arc = math.acos(np.clip(up,-1,1))/math.pi
    loss_arc = 1-math.acos(np.clip(down,-1,1))/math.pi
    return dict(guaranteed_gain_arc_fraction=gain_arc,guaranteed_loss_arc_fraction=loss_arc,
                reference_impulse_real=reference.real,reference_impulse_imag=reference.imag,
                reference_impulse_modulus=central_amplitude, relative_phasor_error=error/R,
                absolute_phasor_error=error, impulse_quadrature_error=quadrature_error,
                min_action_ratio=float(radial_low), max_action_ratio=float(radial_high),
                aligned_phase_min_ratio=float(aligned_low),
                opposed_phase_max_ratio=float(opposed_high)), lo, hi


def cross_at_phases(p, R, length, amp, phases, steps):
    """Fourth-order integration in field position, eliminating p by energy."""
    direction = 1 if p > 0 else -1
    x0 = 0. if direction == 1 else 1.
    grid = np.linspace(x0, 1-x0, 2*steps+1)
    step_size = direction / steps
    source = amp*np.array([bump(float(x)) for x in grid])
    energy_twice = p*p + R*R
    state = np.array([R*np.cos(phases),R*np.sin(phases),np.zeros_like(phases)])

    def rhs(s, minimum):
        w, v, _ = s
        velocity_squared = energy_twice - (w-minimum)**2 - v*v
        if np.any(velocity_squared <= 0):
            raise ValueError("Field stalled inside the drive")
        factor = direction*length / np.sqrt(velocity_squared)
        return np.array([factor*v, -factor*(w-minimum),factor])

    for i in range(0, 2*steps, 2):
        a = rhs(state, source[i])
        b = rhs(state+step_size*a/2, source[i+1])
        c = rhs(state+step_size*b/2, source[i+1])
        d = rhs(state+step_size*c, source[i+2])
        state += step_size*(a+2*b+2*c+d)/6
    w, v, clock = state
    energy = .5*(w*w+v*v)
    speed = direction*np.sqrt(energy_twice-2*energy)
    return energy, speed, clock


def cross_in_time(p0, R, length, amp, angle, upper_clock):
    """Independent integration in oscillator time, evolving the scalar velocity."""
    direction = 1 if p0 > 0 else -1
    begin, end = (0., 1.) if direction > 0 else (1., 0.)
    state = [begin, p0, R*math.cos(angle), R*math.sin(angle)]

    def derivatives(s, y):
        x, p, w, v = y
        relative = w-amp*bump(x)
        return [p/length, amp/length*bump_slope(x)*relative, v, -relative]

    def exit_event(s, y):
        return y[0]-end

    exit_event.direction = direction
    exit_event.terminal = True
    sol = solve_ivp(derivatives, (0.,1.05*upper_clock), state, events=exit_event,
                    method='DOP853', rtol=2e-12, atol=2e-14, max_step=.03)
    if not sol.success or len(sol.t_events[0]) != 1:
        raise ValueError("Independent time integration missed exit")
    _, p, w, v = sol.y_events[0][0]
    energy = .5*(w*w+v*v)
    if abs(energy+.5*p*p-.5*(p0*p0+R*R)) > 2e-11:
        raise ValueError("Local Hamiltonian ledger failed")
    return [energy,p,sol.t_events[0][0]]


def solve_layer(a, p, action, mass, width, amplitude, H):
    R = math.sqrt(2*mass*action/a**3)
    amp, length = mass*amplitude, mass*width
    frozen = transit_bounds(p,R,width,amp)
    if abs(H) >= MAX_ABS_H:
        raise ValueError("Reference curvature-rate assumption already fails at entry")
    conditional = transit_bounds(p,R,width,amp,MAX_ABS_H)
    phases = np.arange(NPHASE if R else 1)*2*math.pi/NPHASE
    coarse = cross_at_phases(p,R,length,amp,phases,256)
    energy, speed, clock = cross_at_phases(p,R,length,amp,phases,512)
    for approx, fine in zip(coarse,(energy,speed,clock)):
        np.testing.assert_allclose(approx, fine, rtol=5e-9, atol=5e-13)
    for j in range(0, len(phases), max(1,len(phases)//8)):
        independent = cross_in_time(p,R,length,amp,phases[j],mass*frozen['max_duration'])
        np.testing.assert_allclose(independent, [energy[j],speed[j],clock[j]],
                                   rtol=4e-10, atol=2e-12)
    if np.any(np.abs(speed)<frozen['min_abs_velocity']) or np.any(clock/mass>frozen['max_duration']):
        raise ValueError("Numerical trajectory outside analytic bounds")
    result = dict(entry_pi=p, entry_H=H, entry_radius=a, entry_energy=.5*R**2,
                  frozen_bounds=frozen, all_phase_bounds=conditional,
                  outgoing_speed_range=[float(speed.min()),float(speed.max())],
                  transit_time_range=[float(clock.min()/mass),float(clock.max()/mass)])
    if R:
        ratios = energy/(.5*R*R)
        if min(ratios) < conditional['min_action_ratio'] or max(ratios) > conditional['max_action_ratio']:
            raise ValueError("Numerical action outside analytic bounds")
        phasor, low, high = phase_enclosure(p,R,mass,width,amp,MAX_ABS_H,phases)
        if np.any(ratios < low) or np.any(ratios > high):
            raise ValueError("Numerical phase map left its phase-specific enclosure")
        result['phasor_bounds'] = phasor
        result.update(phase_radians=phases.tolist(), action_ratio=ratios.tolist(),
                      sampled_range=[float(ratios.min()),float(ratios.max())],
                      uniform_phase_mean=float(ratios.mean()))
    else:
        result["predicted_forward_action"] = a**3*energy[0]/mass
    return result


def run(live):
    params = live['parameters']
    width, amplitude = params['drive_width'], params['drive_amplitude']
    rows = {}
    for row in live['rows']:
        if row['status'] != 'neutral_drive_return':
            continue
        branch = row['events']['drive_up']['left']
        returning = row['return_from_valid_side']
        if returning['pi'] >= 0 or branch['pi'] <= 0 or branch['chi_vel'] or branch['chi']:
            raise ValueError("Invalid incoming data at a drive boundary")
        mass = returning['mass']
        if mass != branch['mass']:
            raise ValueError("Expected a constant neutral mass at both passages")
        forward = solve_layer(branch['a'],branch['pi'],0.,mass,width,amplitude,branch['H'])
        backward = solve_layer(returning['a'],returning['pi'],returning['action'],
                               mass,width,amplitude,returning['H'])
        # Both a zero initial action and the exit scalar velocity are tested.
        resolved_action = row['handover_resolved']['action']
        relative = forward['predicted_forward_action']/resolved_action - 1
        if abs(relative) > 1e-6:
            raise ValueError("Local forward transfer misses the resolved positive control")
        exit_bracket = row['events']['drive_exit_up']
        if abs(forward['outgoing_speed_range'][0]-exit_bracket['right']['pi']) > 1e-8:
            raise ValueError("Local forward scalar recoil misses the coupled solution")
        # Real physical time between passages is known much less precisely than one period.
        elapsed = returning['t']-row['diagnostics']['handover_time']
        rows[row['label']] = dict(forward_layer=forward, return_layer=backward,
                                  forward_action_fractional_error=relative,
                                  neutral_period=2*math.pi/mass,
                                  neutral_cycles_since_handover=elapsed*mass/(2*math.pi))
    if not rows:
        raise ValueError("No returning trajectory")
    return dict(rows=rows, conditional_abs_H_ceiling=MAX_ABS_H,
                phase_points=NPHASE, drive_amplitude=amplitude, drive_width=width)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--live', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = run(json.loads(args.live.read_text()))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
