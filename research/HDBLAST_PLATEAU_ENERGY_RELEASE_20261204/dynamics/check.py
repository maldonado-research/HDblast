"""Transfer an assumed decaying plateau into free radiation on a closed shell."""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
V0 = 0.111
RATES = (0.0, 0.1, 0.3, 1.0, 3.0, 10.0)
TAIL_DECAY_TIMES = 28.0
EVENTS = ("end_acceleration", "new_radiation_equals_vacuum", "new_radiation_majority", "w_reaches_0p32")


@dataclass(frozen=True)
class Initial:
    a: float
    H: float
    mu: float
    dust: float
    kinetic: float
    sheet: float
    phi: float
    pi: float

    @classmethod
    def read(cls, final):
        state = cls(final["a"], final["H"], final["mu"], final["chi_energy"],
                    0.5 * final["pi"] ** 2, final["sheet"], final["phi"], final["pi"])
        rho = V0 + state.dust + state.kinetic + state.sheet
        p = -V0 + state.kinetic + state.sheet / 3
        fried = rho * (2 + rho) + state.mu / state.a**4 - 1 / state.a**2
        np.testing.assert_allclose([rho, p, fried], [final["rho"], final["pressure"], state.H**2],
                                   rtol=8e-13, atol=1e-16)
        if min(state.dust, state.kinetic, state.sheet, state.mu, state.H) <= 0:
            raise ValueError("Expected an expanding positive-mass endpoint")
        return state


def early_state(initial, s, n, produced):
    a = initial.a * math.exp(n)
    v = V0 * math.exp(-s)
    dust = initial.dust * math.exp(-3*n)
    kinetic = initial.kinetic * math.exp(-6*n)
    sheet = initial.sheet * math.exp(-4*n)
    rho = v + produced + dust + kinetic + sheet
    p = -v + (produced + sheet) / 3 + kinetic
    dark = initial.mu / a**4
    hsq = rho * (2 + rho) + dark - 1/a**2
    acceleration = rho * (2 + rho) - 3*(1+rho)*(rho+p) - dark
    return a, v, rho, p, math.sqrt(hsq), acceleration


def positive_run(initial, rate, rtol, step):
    gamma = initial.H * rate

    def rhs(s, y):
        n, new, work, drift = y
        _, v, rho, p, h, _ = early_state(initial, s, n, new)
        # work accumulates the total density lost to expansion, independently
        # of how the density is partitioned between vacuum and new radiation.
        return (h/gamma, v - 4*h*new/gamma, 3*h*(rho+p)/gamma, initial.pi*math.exp(-3*n)/gamma)

    def make_event(index):
        def event(s, y):
            _, v, rho, p, _, acc = early_state(initial, s, y[0], y[1])
            return (-acc, y[1]-v, 2*y[1]-rho, p - 0.32*rho)[index]
        event.direction = 1
        return event

    sol = solve_ivp(rhs, (0, TAIL_DECAY_TIMES), (0., 0., 0., 0.), method="DOP853",
                    events=[make_event(i) for i in range(len(EVENTS))],
                    rtol=rtol, atol=[rtol*1e-3, rtol*1e-11, rtol*1e-5, rtol*1e-8], max_step=step)
    if not sol.success or any(len(t) != 1 for t in sol.t_events):
        raise ValueError("Early transfer or event detection failed")

    def observe(s, n, new, drift):
        a, v, rho, p, h, acc = early_state(initial, s, n, new)
        return dict(elapsed=s/gamma, e_folds=n, radius=a, H=h, rho=rho, vacuum=v,
                    new_radiation=new, new_fraction=new/rho, w=p/rho,
                    scalar_drift=drift, phi=initial.phi+drift,
                    acceleration=acc)

    events = {label: observe(ts[0], states[0][0], states[0][1], states[0][3])
              for label, ts, states in zip(EVENTS, sol.t_events, sol.y_events)}
    if abs(events["end_acceleration"]["acceleration"]) > 5e-15:
        raise ValueError("Acceleration root is not resolved")
    events["end_acceleration"]["acceleration"] = 0.0
    initial_energy = V0 + initial.dust + initial.kinetic + initial.sheet
    ledger = max(abs(early_state(initial, t, n, new)[2] + work - initial_energy)
                 for t, (n, new, work, drift) in zip(sol.t, sol.y.T))
    if ledger > 5e-11 or np.min(sol.y[1]) < 0:
        raise ValueError("Energy conservation or positivity failed")
    majority = events["new_radiation_majority"]
    if not (events["end_acceleration"]["elapsed"] < majority["elapsed"]
            < events["w_reaches_0p32"]["elapsed"]):
        raise ValueError("Expected ordering of radiation and acceleration events")

    # In the late regime, use C=(V+r_new+r_sheet)*a^4. It is positive and
    # almost conserved even when a spans many orders of magnitude.
    tail_s = sol.t[-1]
    tail = observe(tail_s, sol.y[0, -1], sol.y[1, -1], sol.y[3, -1])
    a_tail, h_tail, v_tail = (tail[k] for k in ("radius", "H", "vacuum"))
    r_tail = tail["new_radiation"] + initial.sheet * math.exp(-4 * tail["e_folds"])
    if not (r_tail > v_tail and 4*h_tail < gamma):
        raise ValueError("Late expansion bounds do not apply")
    c_min = (r_tail+v_tail) * a_tail**4
    relative_width = 4*h_tail/(gamma-4*h_tail) * v_tail/(r_tail+v_tail)
    m_dust, m_stiff = initial.dust * initial.a**3, initial.kinetic * initial.a**6

    def frozen_speed_sq(a, c):
        rho = c/a**4 + m_dust/a**3 + m_stiff/a**6
        return a*a*rho*(2+rho) + initial.mu/a**2 - 1

    def frozen_root(c):
        high = max(a_tail, math.sqrt(2*c+initial.mu), 2*m_dust)
        while frozen_speed_sq(high, c) > 0:
            high *= 2
        return math.exp(brentq(lambda log_a: frozen_speed_sq(math.exp(log_a), c),
                               math.log(a_tail), math.log(1.01*high), xtol=1e-14, rtol=9e-16))

    low = frozen_root(c_min)
    high = frozen_root(c_min*(1+relative_width))
    switch = 0.5*low
    if switch <= a_tail:
        raise ValueError("Late regular-variable switch occurred too early")

    log_c = math.log(c_min)
    def vacuum_share(s, a):
        # Returns V*a^4/C_min without taking separate tiny and huge factors.
        return math.exp(math.log(V0) - s + 4 * math.log(a) - log_c)

    def expanding(n, y):
        a = a_tail * math.exp(n)
        c_ratio, log_s, drift = y
        s = math.exp(log_s)
        speed = math.sqrt(frozen_speed_sq(a, c_ratio * c_min))
        return 4*vacuum_share(s, a), gamma*a/(speed*s), initial.pi*initial.a**3/(a**2*speed)

    late = solve_ivp(expanding, (0., math.log(switch/a_tail)), (1., math.log(tail_s), tail["scalar_drift"]),
                     method="DOP853", rtol=rtol, atol=[rtol*1e-4, rtol*1e-4, rtol*1e-8], max_step=0.2)
    if not late.success:
        raise ValueError(late.message)
    c_switch, log_s, drift_switch = late.y[:, -1]
    s_switch = math.exp(log_s)
    speed_switch = math.sqrt(frozen_speed_sq(switch, c_min*c_switch))

    # tau=(t-t_switch)/switch, y=a/switch and speed=da/dt. The acceleration
    # equation is regular at zero speed and continues onto the contracting side.
    def late_fields(tau, y, c_ratio):
        a = switch*y
        s = s_switch + gamma*switch*tau
        v_scaled = c_min / (switch**2 * y**4) * vacuum_share(s, a)
        combined = c_min*c_ratio / (switch**2 * y**4)
        dust = m_dust/(switch*y**3)
        stiff = m_stiff/(switch**4*y**6)
        total = combined + dust + stiff
        pressure = (combined - 4*v_scaled)/3 + stiff
        rho = total/switch**2
        scaled_acc = total*(2+rho) - 3*(1+rho)*(total+pressure) - initial.mu/(switch**2*y**4)
        return total, pressure, scaled_acc, s

    def regular(tau, state):
        y, speed, c_ratio, drift = state
        _, _, acc, s = late_fields(tau, y, c_ratio)
        return speed, y*acc, 4*speed/y*vacuum_share(s, switch*y), initial.pi*initial.a**3/(switch**2*y**3)

    def turn(tau, state):
        return state[1]
    turn.direction = -1
    turn.terminal = True
    end = solve_ivp(regular, (0., 5.), (1., speed_switch, c_switch, drift_switch), method="DOP853",
                    events=turn, rtol=rtol, atol=[rtol*1e-4, rtol*1e-4, rtol*1e-4, rtol*1e-8], max_step=0.06)
    if not end.success or len(end.t_events[0]) != 1:
        raise ValueError("Expected a smooth first maximum of the scale factor")
    t_turn = end.t_events[0][0]
    y_turn, _, final_c, drift = end.y_events[0][0]
    a_turn = y_turn * switch
    total, pressure, acc, s = late_fields(t_turn, y_turn, final_c)
    residual = max(abs(speed**2 - frozen_speed_sq(switch*y, c_min*c))
                   for y, speed, c, phi_change in end.y.T)
    if not low*(1-1e-9) < a_turn < high*(1+1e-9) or acc >= 0 or residual > 1e-8:
        raise ValueError("The smooth turn violates the bounds, sign or constraint")
    if not 0.03+6e-14 < initial.phi + drift < 0.36:
        raise ValueError("Spectator field leaves the assumed constant-coupling plateau")
    return dict(rate=rate, events=events, tail=tail,
                turn=dict(elapsed=s/gamma, e_folds=math.log(a_turn/initial.a), radius=a_turn,
                          phi=initial.phi+drift, scalar_drift=drift, w=pressure/total, density=total/switch**2, acceleration=acc/switch**2),
                bound=dict(lower_radius=low, upper_radius=high,
                           relative_comoving_energy_bracket=relative_width),
                diagnostics=dict(early_energy_residual=ledger, late_speed_sq_residual=residual))


def no_decay(initial):
    # V fixed and H^2 >= V(2+V)-1/a^2 > 0 on the expanding branch. All
    # non-vacuum densities decrease after the chosen initial point.
    n = math.log(2.)
    a, v, rho, p, h, acc = early_state(initial, 0., n, 0.)
    h_min = math.sqrt(V0*(2+V0) - initial.a**-2)
    e0 = V0 + initial.dust + initial.kinetic + initial.sheet
    enthalpy0 = initial.dust + 2*initial.kinetic + 4*initial.sheet/3
    acc_floor = V0*(2+V0) - 3*(1+e0)*enthalpy0 - initial.mu/initial.a**4
    drift_bound = abs(initial.pi) / (3*h_min)
    if h < h_min or acc_floor <= 0 or acc < acc_floor:
        raise ValueError("Unreleased endpoint does not remain on the vacuum-dominated branch")
    if not 0.03+6e-14 < initial.phi-drift_bound < initial.phi+drift_bound < 0.36:
        raise ValueError("Spectator leaves its plateau on the control expansion")
    return dict(rate=0., events={}, turn=None, H_lower_bound=h_min,
                acceleration_lower_bound=acc_floor, scalar_drift_abs_upper_bound=drift_bound,
                at_double_radius=dict(radius=a, H=h, w=p/rho, acceleration=acc, new_radiation=0.))


def efold_solution(initial, rate, n_end):
    # Independently evolve the interacting pair's total density, along with
    # its converted fraction f=new/(V+new). Proper-time integration instead
    # evolves injected radiation and evaluates the exponential vacuum exactly.
    gamma = rate*initial.H
    def rhs(n, state):
        log_pair, f, s = state
        pair = V0*math.exp(log_pair)
        rho = pair + initial.dust*math.exp(-3*n) + initial.kinetic*math.exp(-6*n) + initial.sheet*math.exp(-4*n)
        a = initial.a*math.exp(n)
        h = math.sqrt(rho*(2+rho) + initial.mu/a**4 - 1/a**2)
        return -4*f, (1-f)*(gamma/h - 4*f), gamma/h

    sol = solve_ivp(rhs, (0., n_end), (0., 0., 0.), method="RK45", dense_output=True,
                    rtol=8e-12, atol=[2e-14, 2e-14, 2e-14], max_step=0.06)
    if not sol.success:
        raise ValueError(sol.message)
    def evaluate(n):
        log_pair, f, s = sol.sol(n)
        pair = V0*math.exp(log_pair)
        v, new = pair*(1-f), pair*f
        if abs(v/V0 - math.exp(-s)) > 2e-10:
            raise ValueError("Independent vacuum reconstruction disagrees")
        dust = initial.dust*math.exp(-3*n)
        stiff = initial.kinetic*math.exp(-6*n)
        sheet = initial.sheet*math.exp(-4*n)
        rho = pair+dust+stiff+sheet
        return dict(elapsed=s/gamma, new_fraction=new/rho, w=(-v + (new+sheet)/3 + stiff)/rho)
    return evaluate


def verify_event_clock(initial, rate, events):
    last = max(v["e_folds"] for v in events.values())
    evaluate = efold_solution(initial, rate, last)
    differences = []
    for event in events.values():
        second = evaluate(event["e_folds"])
        differences.extend((abs(second["elapsed"]/event["elapsed"]-1),
                            abs(second["new_fraction"]-event["new_fraction"]),
                            abs(second["w"]-event["w"])))
    worst = max(differences)
    if worst > 2e-9:
        raise ValueError("Independent early-event clocks disagree")
    return worst


def deadlines(initial):
    # Brackets are deliberately broad. The reported values are local
    # sign-changing roots of the one-e-fold deadline in this decay model.
    rows = {}
    for observable, target, event in [("new_fraction", 0.5, "new_radiation_majority"),
                                     ("w", 0.32, "w_reaches_0p32")]:
        def margin(rate):
            return efold_solution(initial, rate, 1.)(1.)[observable] - target
        low, high = 1., 10.
        if not margin(low)<0<margin(high):
            raise ValueError("One-e-fold deadline is not bracketed")
        root = brentq(margin, low, high, xtol=3e-12)
        width = 1e-5
        if not margin(root-width)<0<margin(root+width):
            raise ValueError("The two sides of the reported deadline do not classify")
        proper = positive_run(initial, root, rtol=3e-12, step=0.175)
        if abs(proper["events"][event]["e_folds"]-1) > 1e-8:
            raise ValueError("Proper-time event check failed at the one-e-fold deadline")
        rows[observable] = dict(target=target, rate=root, bracket=[root-width, root+width],
                                proper_time_solver_event_efolds=proper["events"][event]["e_folds"])
    return rows


def compare_runs(coarse, fine):
    metrics = []
    for key in EVENTS:
        for field in ("elapsed", "radius", "H", "new_fraction"):
            x, y = coarse["events"][key][field], fine["events"][key][field]
            metrics.append(abs(x/y-1))
    for field in ("elapsed", "radius", "density", "acceleration"):
        metrics.append(abs(coarse["turn"][field]/fine["turn"][field]-1))
    error = max(metrics)
    if error > 5e-8:
        raise ValueError(f"Numerical refinement failed ({error:g})")
    return error


def calculate():
    rows = []
    for parent in json.loads(PARENT.read_text())["rows"]:
        if parent["status"] != "upper_radius_limit":
            continue
        initial = Initial.read(parent["final"])
        cases = [no_decay(initial)]
        for rate in RATES[1:]:
            coarse = positive_run(initial, rate, rtol=1e-10, step=0.35)
            fine = positive_run(initial, rate, rtol=3e-12, step=0.175)
            fine["diagnostics"]["max_refinement_relative_difference"] = compare_runs(coarse, fine)
            fine["diagnostics"]["max_independent_clock_difference"] = verify_event_clock(initial, rate, fine["events"])
            cases.append(fine)
        rows.append(dict(label=parent["label"], initial=vars(initial), cases=cases, one_efold_rates=deadlines(initial)))
    if len(rows) != 4:
        raise ValueError("Expected the four 4x/8x expanding endpoint states")
    return dict(gamma_over_initial_H=list(RATES), tail_decay_times=TAIL_DECAY_TIMES, rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = calculate()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
