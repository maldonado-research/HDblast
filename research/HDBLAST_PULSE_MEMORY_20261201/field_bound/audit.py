"""Fixed-current Maxwell response to the recorded incoming fields and the initial fields."""
import argparse
import json
from pathlib import Path

import numpy as np


def audit(history, end):
    time = history["t"]
    if not time[0] < end <= time[-1] or np.any(np.diff(time) <= 0):
        raise ValueError("Endpoint outside the increasing radial time grid")
    t = np.append(time[time < end], end)

    def at(key):
        return np.interp(t, time, history[key])

    radius = at("a")
    k = at("K")
    if not np.all(k == 2.54) or np.any(radius <= 0):
        raise ValueError("The bound requires the constant positive gauge coefficient")
    k = float(k[0])
    # The two transverse modes use the coefficient in axial/live/evolve.py.
    scale = np.array([0.04 / np.sqrt(2), 0.04 / np.sqrt(2), 1.])
    incident = np.stack([at("I1"), at("I2"), at("incoming")], axis=1) * scale
    fields = np.array([[at(key)[0] for key in keys] for keys in
                       (("E1", "E2", "X"), ("B1", "B2", "B"))]) * scale
    initial = np.sqrt(k / 2) * radius[0]**2 * fields
    birth_energy = np.sum(initial**2, axis=0)
    steps = np.diff(t)
    # For the per-knot linear input interpolants, a^4 I^2 has degree at most six.
    nodes, weights = np.polynomial.legendre.leggauss(4)
    incoming_energy = np.zeros(3)
    for point, weight in zip((nodes+1)/2, weights/2):
        a = radius[:-1] + point * np.diff(radius)
        i = incident[:-1] + point * np.diff(incident, axis=0)
        incoming_energy += np.sum((2 * weight * steps * a**4)[:, None] * i**2, axis=0)

    # Columns 0:3 start at zero, driven only by the three incident channels.
    # Columns 3:5 propagate the two basis initial states with zero incidence.
    # The matched current cancels in both difference equations.
    y = np.column_stack([np.zeros((2, 3)), np.eye(2)])
    drive_scale = 2 * np.sqrt(2 / k)
    for dt, a, i in zip(steps, (radius[1:]+radius[:-1])/2,
                        (incident[1:]+incident[:-1])/2):
        c = dt / a
        f = y[0] - c * y[1]
        f[:3] += dt * drive_scale * a**2 * i / 2
        mid = f / (1 + dt/k + c*c)
        y[0] = 2*mid - y[0]
        y[1] += 2*c*mid

    transition = y[:, 3:]
    eig = np.linalg.eigvalsh(np.eye(2)-transition@transition.T)
    delta_energy = np.sum(y[:, :3]**2, axis=0)
    remaining = np.sum((transition@initial)**2, axis=0)
    elapsed = float(end-t[0])
    loss_factor = float(-np.expm1(-4*elapsed/k))
    if np.any(delta_energy > (loss_factor+1e-7) * incoming_energy) or np.any(
            remaining < (1-loss_factor-1e-7) * birth_energy):
        raise ArithmeticError("Direct integration violated a finite-time energy bound")
    result = dict(time_birth=float(t[0]), time_end=end, K=k,
                  max_fraction_input_energy=loss_factor,
                  min_fraction_initial_difference_energy=1-loss_factor,
                  numerical_gramian_largest_eigenvalue=float(eig[-1]))
    for name, idx in (("transverse_early", [0]), ("transverse_late", [1]),
                      ("axial", [2]), ("all", [0, 1, 2])):
        e0, inc, actual, memory = [float(np.sum(item[idx])) for item in
                                   (birth_energy, incoming_energy, delta_energy, remaining)]
        result[name] = dict(stored_birth=e0, incoming_energy=inc,
                            late_wave_difference_energy_at_end=actual,
                            initial_field_difference_energy_at_end=memory,
                            late_wave_amplitude_bound_over_birth=(loss_factor*inc/e0)**0.5 if e0 else None)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("history", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with np.load(args.history) as h:
        result = [audit(h, t) for t in (6.6805, 7.05)]
    args.output.write_text(json.dumps(result, allow_nan=False, indent=2)+"\n")
