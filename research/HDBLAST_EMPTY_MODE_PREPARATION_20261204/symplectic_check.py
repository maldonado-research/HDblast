"""Check the smooth static rectifier against a fourth-order symplectic integrator.

Use s=Omega*t and scale both positions by sqrt(2 U0)/Omega. The four state
entries are the high and low positions and their derivatives with respect to s.
The free second donor remains at its initial energy throughout the experiment.
Only the Python standard library is required.
"""

import argparse
import json
import math
from pathlib import Path


def integrate(angle, ratio, epsilon, eta, step):
    initial_x = math.cos(angle)
    state = (initial_x, 0.0, 0.0, 0.0)
    zeroes = []
    max_energy_error = 0.0
    first_weight = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
    composition = (first_weight, 1.0 - 2.0 * first_weight, first_weight)

    def forces(x, y):
        length = math.hypot(x, epsilon)
        shape = x * x / (length + epsilon)
        return -x + eta * ratio * y * x / length, -ratio**2 * y + eta * ratio * shape

    def advance(start, h):
        # Compose three kick-drift-kick steps. The middle step runs backward.
        x, y, px, py = start
        for weight in composition:
            delta = h * weight
            fx, fy = forces(x, y)
            px += 0.5 * delta * fx
            py += 0.5 * delta * fy
            x += delta * px
            y += delta * py
            fx, fy = forces(x, y)
            px += 0.5 * delta * fx
            py += 0.5 * delta * fy
        return x, y, px, py

    for index in range(math.ceil(6 * math.pi / step)):
        forward = advance(state, step)
        x, y, px, py = forward
        shape = x * x / (math.hypot(x, epsilon) + epsilon)
        energy = px**2 + py**2 + x**2 + (ratio*y)**2 - 2 * eta * ratio * y * shape
        max_energy_error = max(max_energy_error, abs(energy - initial_x**2))
        if (state[0] > 0 and x <= 0) or (state[0] < 0 and x >= 0):
            # Locate this zero without changing the uniform grid for subsequent motion.
            lo, hi = 0.0, step
            for _ in range(48):
                mid = 0.5 * (lo + hi)
                if state[0] * advance(state, mid)[0] > 0:
                    lo = mid
                else:
                    hi = mid
            offset = 0.5 * (lo + hi)
            zeroes.append(index * step + offset)
            if len(zeroes) == 6:
                return zeroes, advance(state, offset), max_energy_error
        state = forward
    raise ArithmeticError("Six donor zeroes were not reached")


def close(name, computed, reference, *, atol=1e-15, rtol=2e-9):
    if not math.isclose(computed, reference, abs_tol=atol, rel_tol=rtol):
        raise ValueError(f"{name} differs: computed {computed:.15g}, reference {reference:.15g}")


def check(reference):
    omega, slow = reference["omega_high1"], reference["omega_slow"]
    ratio = slow / omega
    energy_scale = reference["initial_energy_per_copy"]
    epsilon = reference["epsilon_physical"] / reference["displacement_unit"]
    close("scaled smoothing length", epsilon, 0.05)
    close("displacement unit", reference["displacement_unit"], math.sqrt(2 * energy_scale) / omega)
    close("main coupling", reference["coupling_g"] / (omega * slow), 0.96)
    target = reference["energy_comparison"]

    for eta, group in ((0.90, "smooth_even_lower_coupling"), (0.96, "smooth_even")):
        for label in ("center", "half_positive"):
            angle = reference["preparation_angles"][label]
            recorded = reference["results"][group][label]
            event = recorded["sixth_zero"]
            coarse, fine = (integrate(angle, ratio, epsilon, eta, h) for h in (0.0025, 0.00125))
            zeroes, (x, y, px, py), max_error = fine
            _, coarse_state, coarse_error = coarse
            energy = energy_scale * (py**2 + (ratio*y)**2)
            coarse_energy = energy_scale * (coarse_state[3]**2 + (ratio*coarse_state[1])**2)
            close("step-halved slow energy", energy, coarse_energy)
            if max(max_error, coarse_error) > 2e-10:
                raise ArithmeticError(f"Energy conservation failed for {eta} / {label}")
            if len(recorded["zero_times_proper"]) != len(zeroes):
                raise ValueError("Reference event count differs")
            for index, (t, ref) in enumerate(zip(zeroes, recorded["zero_times_proper"])):
                close(f"zero {index+1} time", t / omega, ref)
            close("sixth zero time", zeroes[-1] / omega, recorded["sixth_zero_proper_time"])
            close("slow energy", energy, event["slow_energy"])
            close("fast energy at switch", energy_scale * (px**2 + x**2), event["high1_energy"])
            close("signed slow coordinate", ratio*y, event["slow_displacement_quadrature"])
            close("signed slow momentum", py, event["slow_momentum_quadrature"])
            phase = math.atan2(py, ratio*y)
            phase_error = math.remainder(phase - event["slow_phase_radians"], 2*math.pi)
            close("slow phase", phase_error, 0.0, atol=2e-9)
            shape_at_cut = x*x / (math.hypot(x, epsilon) + epsilon)
            cut_work = 2 * energy_scale * eta * ratio * y * shape_at_cut
            close("switch work", cut_work, event["work_to_disconnect"], atol=1e-15)
            if abs(cut_work) > 1e-15 or (energy > target) != (eta == 0.96):
                raise ArithmeticError("Switch work or threshold result changed")
            print(f"eta={eta:.2f} {label:13s}  t6={zeroes[-1]/omega:.12f}  "
                  f"E_s={energy:.12f}  phase={phase:.9f}  max |dH|/U0={max_error:.2e}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path,
                        default=Path(__file__).with_name("rectifier-results.json"))
    args = parser.parse_args()
    check(json.loads(args.reference.read_bytes()))
