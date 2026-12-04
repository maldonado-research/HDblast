"""Classical potential-barrier gates at the four expanding parent endpoints."""

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

PARENT = Path(__file__).resolve().parents[2] / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs"


def relative_barrier(b):
    if not 0 <= b < 0.5:
        raise ValueError("The barrier parameter must lie in [0,1/2)")
    return b**3 * (2 - b) / (1 - 2*b)


def barrier_gate(state, vacuum):
    radius = state["a"]
    nonvacuum = state["sheet"] + state["chi_energy"] + state["pi"]**2/2
    h_floor = math.sqrt(vacuum*(2+vacuum) - radius**-2)
    if radius*h_floor <= 1 or state["mu"] < 0:
        raise ArithmeticError("Endpoint does not satisfy the monotone energy assumptions")
    common = state["mu"]/radius**4 + state["B"]**2 + nonvacuum**2
    cases = {
        "positive_enthalpy": common + 2*(1+vacuum)*nonvacuum,
        "spectator_dust": common + 2*(1+vacuum)*(state["sheet"] + state["pi"]**2/2),
    }
    gates = {}
    for name, budget in cases.items():
        # This rationalized root preserves a barrier much smaller than V.
        max_height = budget/(math.sqrt((1+vacuum)**2 + budget) + 1 + vacuum)
        b_max = brentq(lambda b: relative_barrier(b) - max_height/vacuum,
                       0, .25, xtol=1e-16)
        if abs(relative_barrier(b_max)*vacuum/max_height - 1) > 3e-13:
            raise ArithmeticError("Barrier energy did not reproduce the budget root")
        gates[name] = dict(available_gravity=budget, max_height_over_V=max_height/vacuum,
                           maximum_b=b_max)
    b_free = brentq(lambda b: vacuum*relative_barrier(b) - state["sheet"],
                    0, .25, xtol=1e-16)
    primary_delta = vacuum*relative_barrier(.0003)
    secondary_delta = vacuum*relative_barrier(.0002)
    threshold = vacuum*relative_barrier(.001)
    extra_fluence = max(0., threshold - state["sheet"])
    return dict(radius=radius, starting_sheet=state["sheet"], H_lower_bound=h_floor,
                no_pulse_maximum_b=b_free, barrier_to_initial_sheet_b_0p0003=primary_delta/state["sheet"],
                barrier_to_initial_sheet_b_0p0002=secondary_delta/state["sheet"],
                barrier_height_limits=gates,
                two_sided_incident_fluence_required_b_0p001=extra_fluence,
                incoming_energy_per_unit_solid_angle_required_b_0p001=extra_fluence*radius**3)


def quintic(start, end):
    """Polynomial on [0,1] matching both endpoints, velocities, and accelerations."""
    p, v, a = start
    f, w, b = end
    coefficients = [p, v, a/2]
    remaining = [f-p-v-a/2, w-v-a, b-a]
    coefficients.extend(np.linalg.solve([[1,1,1],[3,4,5],[6,12,20]], remaining))
    return np.polynomial.Polynomial(coefficients)


def smooth_waveform(offset, b, vacuum, H, coupling, damping):
    """Time-reversed downhill trajectory and finite smooth launch/landing pieces."""
    A = 12*vacuum/(1-2*b)
    width = math.sqrt(A*b)  # unit small oscillation frequency at the false state
    saddle_distance = width*b
    d = 3*H + damping + 2*coupling**2
    delta = vacuum*relative_barrier(b)
    min_fluence = d*delta/(2*coupling**2)

    def restoring(y):
        return y*(1-y)*(1-b*y)

    def rhs(t, state):
        y, v, _ = state
        return [v, -d*v-restoring(y), v*v]

    def near_minimum(t, state):
        return state[0]-offset

    near_minimum.terminal = True
    near_minimum.direction = -1
    solution = solve_ivp(rhs, (0, 200), (1-offset,0.,0.), method="DOP853",
                         atol=2e-14, rtol=2e-12, max_step=.2, events=near_minimum,
                         dense_output=True)
    if not solution.success or len(solution.t_events[0]) != 1:
        raise ArithmeticError("Downhill trajectory missed the terminal event")
    t_segment = solution.t_events[0][0]
    y, v, damping_integral = solution.y_events[0][0]
    initial = (0.,0.,0.)
    first_join = (y, -v, -d*v-restoring(y))
    last_join = (1-offset, 0., -restoring(1-offset))
    end = (1+offset, 0.,0.)
    ramp1, ramp2 = quintic(initial,first_join), quintic(last_join,end)

    def incident(y, v, acceleration):
        return saddle_distance*(acceleration + d*v + restoring(y))/(4*coupling)

    def ramp_wave(ramp):
        dv, da = ramp.deriv(), ramp.deriv(2)
        return lambda t: incident(ramp(t),dv(t),da(t))

    def reverse_wave(t):
        return -d*saddle_distance*solution.sol(t_segment-t)[1]/(2*coupling)

    incoming_ramp1, incoming_ramp2 = ramp_wave(ramp1), ramp_wave(ramp2)
    t_stop = 2+t_segment
    def make_segment_rhs(signal):
        def propagate(t, state):
            y, v, _, _ = state
            inc = signal(t)
            acceleration = 4*coupling*inc/saddle_distance - d*v - restoring(y)
            return (v, acceleration, 2*inc**2/min_fluence, inc/saddle_distance)
        return propagate

    # Solve the receiver independently from its force starting exactly at rest.
    state = np.zeros(4)
    peak_error = 0.
    for length, signal, expected in (
        (1., incoming_ramp1, ramp1), (t_segment, reverse_wave,
                                      lambda t: solution.sol(t_segment-t)[0]),
        (1., incoming_ramp2, ramp2)):
        last_result = solve_ivp(make_segment_rhs(signal),[0,length],state,
                                method="DOP853",rtol=4e-13,atol=1e-15,
                                max_step=.1,dense_output=True)
        if not last_result.success:
            raise ArithmeticError(last_result.message)
        t_check = np.linspace(0,length,41)
        peak_error = max(peak_error,max(abs(last_result.sol(t_check)[0]-expected(t_check))))
        state=last_result.y[:,-1]
    if state[0] < 1+.8*offset or peak_error > .05*offset:
        raise ArithmeticError("Open-loop replay failed to reach the other side of the saddle")

    side = brentq(lambda t: last_result.sol(t)[0]-1, 0,1)
    crossing = last_result.sol(side)
    crossing_time = 1 + t_segment + side
    energy_at_crossing = delta + .5*(saddle_distance*crossing[1])**2
    fluence_ceiling = 2*coupling**2/d * min_fluence*crossing[2]
    area_penalty = d*saddle_distance**2/crossing_time * (1-2*coupling*crossing[3]/d)**2
    finite_time_ceiling = fluence_ceiling - area_penalty
    if finite_time_ceiling < energy_at_crossing*(1-1e-10):
        raise ArithmeticError("Measured crossing violated the finite-time signed-area gate")

    # Total input by direct waveform integration and by accumulating the force
    # in the independent receiver must agree.
    parts = [quad(lambda t: 2*func(t)**2/min_fluence, 0,1,epsabs=1e-13)[0]
             for func in (incoming_ramp1,incoming_ramp2)]
    parts.append((d*saddle_distance/coupling)**2 * damping_integral/(2*min_fluence))
    ratio = math.fsum(parts)
    if abs(ratio-state[2]) > 2e-10 or not ratio > 1:
        raise ArithmeticError("Two-sided waveform fluence mismatch")
    return dict(end_offset=offset, duration=t_stop, incoming_to_infimum=ratio,
                measured_final_y=state[0], infimum_two_sided_fluence=min_fluence,
                b=b, field_width=width, H=H, coupling=coupling, damping=damping,
                signed_area_gate_over_crossing_energy=finite_time_ceiling/energy_at_crossing,
                crossing_time=crossing_time)


def run():
    rows = json.loads((PARENT/"holdout.json").read_text())["rows"]
    vacuum = json.loads((PARENT/"plateau.json").read_text())["plateau_potential"]
    limits = {row["label"]:barrier_gate(row["final"],vacuum) for row in rows
              if row["status"] == "upper_radius_limit"}
    if len(limits) != 4:
        raise ArithmeticError("Missing expanding endpoint")
    # Damping and coupling in these variational controls describe a separate
    # receiver. Their values are illustrative, independently of the sheet model.
    h = limits["oct_mesh_center"]["H_lower_bound"]
    pulses = [smooth_waveform(offset,.001,vacuum,h,.3,.5) for offset in (.02,.01,.005)]
    if not all(a["incoming_to_infimum"] > b["incoming_to_infimum"]
               for a,b in zip(pulses,pulses[1:])):
        raise ArithmeticError("Refined forcing profiles did not approach the analytic cost")
    return dict(plateau=vacuum, live_endpoints=limits, passive_receiver_controls=pulses)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",required=True,type=Path)
    args=parser.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(run(),sort_keys=True,indent=2,allow_nan=False)+"\n")
