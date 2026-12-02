"""Minimum wall-incident energy on the archived, pre-birth shell trajectory."""
import argparse
import json
from pathlib import Path

import numpy as np


def field_map(time, radius, gauge, terminal_gauge):
    """Implicit midpoint homogeneous transitions and input columns in terminal energy coordinates."""
    dt = np.diff(time)
    a = (radius[1:] + radius[:-1]) / 2
    k = (gauge[1:] + gauge[:-1]) / 2
    # The axial eigenvalue in the parent Maxwell equation is 2.
    rho = dt / k
    upper = dt * k / (a * terminal_gauge)
    lower = dt * terminal_gauge / (a * k)
    det = 1 + rho + (dt/a)**2
    transition = np.column_stack((2/det-1, -2*upper/det, 2*lower/det, 2*(1+rho)/det-1))
    source = (2 / np.sqrt(terminal_gauge) / det)[:, None] * np.column_stack((np.ones_like(dt), lower))
    return transition, source


def response_kernel(transition, source):
    """Return the two endpoint responses to one unit of forcing per step per unit time."""
    kernel = np.empty_like(source)
    # Backward product of homogeneous transitions. Its size stays 2 by 2.
    h0, h1, h2, h3 = 1., 0., 0., 1.
    for j in range(len(source)-1, -1, -1):
        b0, b1 = source[j]
        kernel[j, 0] = h0*b0 + h1*b1
        kernel[j, 1] = h2*b0 + h3*b1
        a, b, c, d = transition[j]
        h0, h1, h2, h3 = (h0*a + h1*c, h0*b + h1*d,
                          h2*a + h3*c, h2*b + h3*d)
    return kernel


def integrate_forward(transition, source, impulse):
    y0, y1 = 0., 0.
    for (a, b, c, d), (b0, b1), step in zip(transition, source, impulse):
        y0, y1 = a*y0+b*y1+b0*step, c*y0+d*y1+b1*step
    return np.array([y0, y1])


def tail_sum(values):
    return np.append(np.cumsum(values[::-1])[::-1], 0.)


def integrated_input(time, radius, inward):
    # With linear a and I, a^4 I^2 is degree six on each history interval.
    points, weights = np.polynomial.legendre.leggauss(4)
    total = 0.
    for xi, weight in zip((points+1)/2, weights):
        a = radius[:-1] + xi*np.diff(radius)
        i = inward[:-1] + xi*np.diff(inward)
        total += np.dot(np.diff(time), weight * a**4 * i**2)
    return float(total)


def last_window(time, capacity, target):
    sufficient = np.flatnonzero(capacity >= target)
    if not len(sufficient):
        return None
    i = sufficient[-1]
    if i+1 == len(time):
        raise ValueError("The zero-length window should have zero capacity")
    return [float(time[i]), float(time[i+1])]


def compute(history, target, subdivisions):
    keys = ("t", "a", "K", "I", "X", "B")
    t, a, k, inc, electric, magnetic = (np.asarray(history[key]) for key in keys)
    if (min(k) <= 0 or min(a) <= 0 or np.any(np.diff(t) <= 0) or t[0] != 0
            or electric[0] != 0 or magnetic[0] != 0 or np.any(history["D"] != 0)):
        raise ValueError("Expected zero initial axial fields, no charges and a positive smooth background")
    tb, kb = t[-1], k[-1]
    state = np.sqrt(kb/2)*a[-1]**2*np.array([electric[-1], magnetic[-1]])
    uniform_time = np.empty((len(t)-1, subdivisions))
    for sub in range(subdivisions):
        uniform_time[:, sub] = t[:-1] + np.diff(t)*(sub/subdivisions)
    finer = np.append(uniform_time.ravel(), t[-1])
    radius, gauge, inward = (np.interp(finer, t, x) for x in (a, k, inc))
    dt = np.diff(finer)
    transition, source = field_map(finer, radius, gauge, kb)
    kernel = response_kernel(transition, source)
    input_wave = np.sqrt(2)*((radius[:-1]+radius[1:])/2)**2*(inward[:-1]+inward[1:])/2
    budget = np.dot(dt, input_wave**2)
    xx = tail_sum(dt*kernel[:,0]**2)
    xy = tail_sum(dt*kernel[:,0]*kernel[:,1])
    yy = tail_sum(dt*kernel[:,1]**2)
    gain = .5*(xx + yy + np.hypot(xx-yy, 2*xy))
    gramian = np.array([[xx[0], xy[0]], [xy[0], yy[0]]])
    adjoint = np.linalg.solve(gramian, state)
    optimal_wave = kernel @ adjoint
    optimal_energy = np.dot(dt, optimal_wave**2)
    optimal_replay = integrate_forward(transition, source, dt*optimal_wave)
    actual_replay = kernel.T @ (dt*input_wave)
    if (np.linalg.norm(optimal_replay-state)/np.linalg.norm(state) > 1e-5
            or abs(optimal_energy - state@adjoint) > 2e-6*optimal_energy):
        raise ArithmeticError("The optimal waveform failed its forward replay")
    # Signed wall flux plus scalar work, followed by Gronwall. For the linearly
    # interpolated positive K, |d ln K| integrates exactly to each variation in ln K.
    log_gain_bound = tail_sum(abs(np.diff(np.log(gauge))))
    analytic_budget = integrated_input(t, a, inc)
    variation_gain = np.exp(log_gain_bound)
    norm_gain = tail_sum(4 * dt * variation_gain[1:] / np.minimum(gauge[:-1], gauge[1:]))
    analytic_gain = np.minimum(variation_gain, norm_gain)
    capacity = analytic_budget * analytic_gain
    analytic_window = last_window(finer, capacity, target)
    # A digit-rounded cutoff safely past the first excluded knot.
    conservative_late_start = np.ceil(analytic_window[1]*1000)/1000
    late_index = int(np.searchsorted(finer, conservative_late_start, side="right") - 1)
    peak = int(np.argmax(gauge))
    if np.any(np.diff(gauge[peak:]) > 0):
        raise ValueError("Expected nonincreasing K from the first maximum to birth")
    peak_bound = 4*(tb-finer[peak])/kb
    storage = float(state@state)
    if np.any(gain > analytic_gain*(1+3e-6)):
        raise ArithmeticError("Numerical gain exceeded the passivity bound")
    # After K reaches its final constant plateau the exact Gramian is I - Phi Phi^T,
    # independently bounding the sharp gain in that time window by 1-exp(-4*duration/K).
    start_plateau = np.flatnonzero(gauge != kb)[-1]+1 if np.any(gauge!=kb) else 0
    plateau_bound = -np.expm1(-4*(tb-finer[start_plateau])/kb)
    if gain[start_plateau] > plateau_bound+1e-6:
        raise ArithmeticError("Late constant-K interval failed its independent check")
    return dict(subdivisions=subdivisions, birth_time=tb, native_intervals=len(t)-1,
                midpoint_wave_energy=budget, gross_incident_quadrature=analytic_budget,
                actual_storage=storage, required_storage=target,
                gramian=gramian.tolist(), eigenvalues=np.linalg.eigvalsh(gramian).tolist(),
                minimum_incident_for_required_storage=target/gain[0],
                minimum_incident_for_actual_storage=storage/gain[0],
                minimum_incident_for_actual_electric_and_magnetic_state=optimal_energy,
                optimal_replay_relative_error=np.linalg.norm(optimal_replay-state)/np.linalg.norm(state),
                actual_replay_relative_error=np.linalg.norm(actual_replay-state)/np.linalg.norm(state),
                fraction_of_gross_incident_needed_for_the_same_state=optimal_energy/analytic_budget,
                K_total_log_variation=log_gain_bound[0], universal_energy_gain_bound=np.exp(log_gain_bound[0]),
                minimum_incident_from_total_log_variation=target*np.exp(-log_gain_bound[0]),
                latest_numerical_start_at_fixed_budget=last_window(finer,analytic_budget*gain,target),
                analytic_capacity_crosses_target=analytic_window, analytic_exclusion_from=conservative_late_start,
                analytic_upper_storage_from_exclusion=capacity[late_index],
                first_K_maximum=finer[peak], maximum_K=gauge[peak],
                upper_gain_after_first_K_maximum=peak_bound,
                upper_storage_after_first_K_maximum=peak_bound*analytic_budget,
                final_plateau_start=finer[start_plateau], constant_K_late_energy_gain=gain[start_plateau],
                analytic_constant_K_late_gain_limit=plateau_bound,
                maximum_storage_with_all_incident_energy_after_K_plateaus=analytic_budget*gain[start_plateau])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("previous", type=Path, help="energy_ceiling.json from the previous pulse study")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    finest = json.loads(args.previous.read_bytes())[-1]
    if (finest["log2_pairs"],finest["steps"]) != (13,4096):
        raise ValueError("Missing finest pulse benchmark")
    target = finest["required_initial_storage"]["minimum_axial_energy"]
    with np.load(args.history) as history:
        result = [compute(history, target, n) for n in (1, 2)]
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
