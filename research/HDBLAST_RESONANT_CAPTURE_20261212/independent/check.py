"""Solve coherent capture using a common outgoing null cut for donor and receiver."""
import argparse
import json
from math import cos, exp, log, pi, sin, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp


REFERENCE = "HDBLAST_PULSE_STORAGE_20261212/independent/check.py"
A0 = 4.7


def trajectory(reference, energy0, omega, couplings, angle, profile, tight):
    potential = reference["potential"]
    gamma = reference["DRAG"]
    width, shoulder = reference["D"], reference["S"]
    r0 = .999*A0
    mu0 = A0*A0
    end_s = 4*pi/omega
    beta0 = mu0/(4*energy0) + energy0/r0**2
    v0 = sqrt(beta0**2-1-r0**2)
    focus0 = (beta0+v0)/energy0-2/r0**2
    tau1, a1, h1 = reference["first_ray"](A0, r0)
    freqs = np.array([omega, 4*omega])
    gvec = np.array(couplings)
    # s, R, B_s/E, tau, a, W, phi, a³ u, a⁴ r, mass loss,
    # incident, prompt, damping, pressure work, donor modes.
    init = [0., r0, focus0, tau1, a1, 1+h1, 0., 0., 0., 0.,
            0., 0., 0., 0., cos(angle), sin(angle), 0., 0.]

    def local(y):
        _, R, focus, _, a, W, phi, z, rad_constant = y[:9]
        modes = y[14:]
        energy = energy0*.5*(1+modes@modes)
        plus = energy*(focus+2/R**2)
        minus = (1+R*R)/plus
        beta, v = .5*(plus+minus), .5*(plus-minus)
        mass = 4*energy*(beta-energy/R**2)
        bs, bw = energy*focus, a*W
        V, slope = potential(phi)[:2]
        u = z/a**3
        rad = rad_constant/a**4
        density = V+u*u/2+rad
        H = W-1-density
        return energy, minus, v, mass, bs, bw, V, slope, u, rad, density, H

    def rhs(y, active):
        R, a, W, phi = y[1], y[4], y[5], y[6]
        energy, minus, v, mass, bs, bw, V, slope, u, rad, density, H = local(y)
        osc = y[14:]
        deriv = np.zeros_like(y)
        j = power = 0.
        if active:
            signal = gvec@osc[2:]
            power = energy0*.5*signal**2
            deriv[14:16] = bs*freqs*osc[2:]
            deriv[16:] = -bs*(freqs*osc[:2]+.5*gvec*signal)
            j = -bs/bw*sqrt(energy0/a**3)*signal
        b = profile(phi)
        prompt = (j-b*u)**2
        damping = gamma*u*u
        pressure = u*u/2-V+rad/3
        deriv[:14] = [bs, bs*v, bs*(-R/energy-2*minus/R**3), bw, bw*a*H,
                      bw*(1/a**2-2*mass/a**4-W*(3*u*u+4*rad)), bw*u,
                      bw*a**3*(b*(2*j-b*u)-gamma*u-slope), bw*a**4*(prompt+damping),
                      4*power*bs*bs, 2*power*bs*bs/bw, bw*a**3*prompt, bw*a**3*damping,
                      bw*3*H*a**3*pressure]
        return deriv

    def cutoff(t, y): return y[0]-end_s
    def crest(t, y): return y[6]-width
    def gate(t, y): return y[6]-(width+shoulder)
    def reverse(t, y): return y[7]
    def bounce(t, y): return local(y)[-1]
    def finish(t, y): return y[3]-tail_time-25
    def contact(t, y): return y[4]-y[1]
    def exterior(t, y): return min(y[2], y[5])-1e-10
    def small(t, y): return y[4]-4.1
    def maximum(t, y): return local(y)[-1]
    for event in (cutoff, crest, gate, reverse, bounce, finish, contact, exterior, small, maximum):
        event.direction = -1 if event in (contact, exterior, reverse, small, maximum) else 1
        event.terminal = True
    options = dict(method="DOP853", dense_output=True, rtol=2e-13 if tight else 3e-12,
                   atol=1e-15 if tight else 4e-14)

    def advance(t, state, targets, step, active=False):
        events = (*targets, contact, exterior)
        segment = solve_ivp(lambda x, y: rhs(y, active), (t, t+8.), state, events=events,
                            max_step=step/(2 if tight else 1), **options)
        hits = [event for event, times in zip(events, segment.t_events) if len(times)]
        if not segment.success or len(hits) != 1 or hits[0] not in targets:
            raise ArithmeticError(f"Junction or end event failure for {targets[0].__name__}: {hits}")
        return segment, hits[0]

    y = np.array(init)
    t = 0.
    parts = []
    states = {}
    # Resolve both potential joins in the pulse or later. Keep the full pulse
    # even when a first-ascent failure is already known.
    while "tail" not in states:
        targets = [cutoff]
        if "reverse" not in states and "gate" not in states:
            targets += [gate if "crest" in states else crest, reverse]
        segment, hit = advance(t, y, targets, .000013, True)
        t, y = segment.t[-1], segment.y[:, -1]
        parts.append(segment)
        states["tail" if hit == cutoff else hit.__name__] = y
    tail_time = y[3]
    if "reverse" not in states:
        for target, step in [(crest, .00005), (gate, .000006), (bounce, .01), (finish, .01)]:
            if target.__name__ in states:
                continue
            if target in (crest, gate):
                stops = (target, reverse, small, finish)
            elif target == bounce:
                stops = (target, small, finish)
            else:
                stops = (target, maximum)
            segment, hit = advance(t, y, stops, step)
            t, y = segment.t[-1], segment.y[:, -1]
            parts.append(segment)
            states[hit.__name__] = y
            if hit != target:
                break

    min_gap = min_lapse = float("inf")
    max_mass = max_constraint = max_energy = 0.
    for segment in parts:
        for state in segment.sol(np.linspace(segment.t[0], segment.t[-1], 301)).T:
            R, a, loss = state[1], state[4], state[9]
            values = local(state)
            m, density, h = values[3], values[-2], values[-1]
            min_gap = min(min_gap, a-R)
            min_lapse = min(min_lapse, 1+R*R-m/R**2, 1+a*a-m/a**2)
            max_mass = max(max_mass, abs(mu0-loss-m))
            max_constraint = max(max_constraint, abs(h*h+1/a**2-density*(2+density)-m/a**4))
            max_energy = max(max_energy, abs(a**3*density+state[13]-state[10]))
    if min(min_gap, min_lapse) <= 0 or max_mass > 1e-8 or max_constraint > 1e-9 or max_energy > 1e-8:
        raise ArithmeticError(f"Junction error {max_mass}, {max_constraint}, {max_energy}, gaps {min_gap}, {min_lapse}")

    def snapshot(state):
        _, _, v, mu, _, _, V, _, u, rad, density, h = local(state)
        return dict(tau=state[3], elapsed=state[3]-tail_time, a=state[4], H=h, phi=state[6], velocity=u,
                    r=rad, V=V, mu=mu, donor_radius=state[1], donor_speed=v, received=state[10],
                    density=density, prompt=state[11], damping=state[12], pressure_work=state[13])

    records = {name:snapshot(state) for name, state in states.items()}
    tail = records["tail"]
    if "bounce" in records and "finish" in records:
        records.update(late(reference, records["finish"], profile, tight))
    return dict(records, front_time=tau1, min_sampled_gap=min_gap, min_sampled_lapse=min_lapse,
                max_mass_ledger_error=max_mass, max_receiver_constraint_error=max_constraint,
                max_energy_ledger_error=max_energy, prompt_fraction=tail["prompt"]/tail["received"],
                damping_fraction=tail["damping"]/tail["received"])


def late(reference, cut, profile, tight):
    """Use an acceleration equation after the early solution on null cuts."""
    mu = cut["mu"]
    gamma, m2, minimum = (reference[key] for key in ("DRAG", "M2", "FIELD_ZERO"))
    initial = [log(cut["a"]), cut["H"], minimum-cut["phi"], cut["velocity"], sqrt(2*cut["r"])]
    tail_time = cut["tau"]-cut["elapsed"]

    def local(y):
        n, H, x, u, z = y
        a, V, r = exp(n), .5*m2*x*x, .5*z*z
        density = V+.5*u*u+r
        accel = density*(2+density)-mu/a**4-(1+density)*(3*u*u+4*r)
        return a, V, r, density, accel

    def rhs(t, y):
        n, H, x, u, z = y
        drag = gamma + profile(minimum-x)**2
        return H, local(y)[-1]-H*H, -u, m2*x-(3*H+drag)*u, drag*u*u/z-2*H*z

    def acceleration(t, y): return local(y)[-1]
    def equality(t, y):
        _, _, r, density, _ = local(y)
        return 2*r-density

    acceleration.direction = -1
    equality.direction = 1
    sol = solve_ivp(rhs, (cut["elapsed"], 5000.), initial, method="DOP853",
                    events=(acceleration, equality), rtol=3e-13 if tight else 3e-12,
                    atol=1e-16 if tight else 1e-15, max_step=2. if tight else 4.)
    if not sol.success or any(len(hits)!=1 for hits in sol.t_events):
        raise ArithmeticError("Late evolution must reach radiation equality and deceleration")
    max_constraint = 0.
    for y in sol.y.T:
        n, H, x, u, z = y
        a, V, r, density, accel = local(y)
        lhs = H*H+1/a**2
        rhs_friedmann = density*(2+density)+mu/a**4
        max_constraint = max(max_constraint, abs(lhs-rhs_friedmann)/lhs)
        if min(H, u, x, z) <= 0. or minimum-x <= reference["D"]+reference["S"]:
            raise ArithmeticError("Trajectory left the expanding descending branch")
    if max_constraint > 1e-8:
        raise ArithmeticError(f"Late constraint error {max_constraint}")

    def snapshot(t, y):
        n, H, x, u, z = y
        a, V, r, density, accel = local(y)
        return dict(tau=t+tail_time, elapsed=t, a=a, H=H, phi=minimum-x, velocity=u, r=r,
                    V=V, mu=mu, density=density, acceleration=accel, radiation_share=r/density,
                    friedmann_ratio=H*H/(2*r))

    return dict(acceleration=snapshot(sol.t_events[0][0], sol.y_events[0][0]),
                equality=snapshot(sol.t_events[1][0], sol.y_events[1][0]),
                late=snapshot(sol.t[-1], sol.y[:, -1]), max_late_scaled_constraint=max_constraint)


def sources(research):
    reference = runpy.run_path(str(research/REFERENCE))
    handoff = json.loads((research/reference["HANDOFF"]).read_bytes())
    omega = json.loads((research/reference["CORE"]).read_bytes())["omega_high1"]
    rows = [r for r in json.loads((research/reference["HOLDOUT"]).read_bytes())["rows"]
            if r["grid"]=="oct_mesh" and r["status"]=="upper_radius_limit"]
    if sorted(r["case"] for r in rows) != ["center", "half_positive"]:
        raise ValueError("Expected the two archived preparations")
    for row in rows:
        energy = row["U0"]
        if energy != handoff["retained_energy_unit"]:
            raise ValueError("Inconsistent source energy normalization")
        yield row["case"], (reference, energy, omega, handoff["high_native_couplings"], row["angle_radians"])


def coupling(phi):
    x = 1.e6*phi
    return 95*(x*x+.1**2)**(-.1)/(1+(x/69)**2)


def calculate(research):
    profiles = {"reference": coupling}
    out = {}
    for name, args in sources(research):
        out[name] = {}
        for label, profile in profiles.items():
            coarse, fine = (trajectory(*args, profile, tight) for tight in (False, True))
            if coarse.keys() != fine.keys():
                raise ArithmeticError("Refinement changed the event set")
            difference = max(abs(value-coarse[event][key])/max(1., abs(value))
                             for event, values in fine.items() if isinstance(values, dict)
                             for key, value in values.items())
            if difference > 1e-7:
                raise ArithmeticError(f"Null-clock refinement failed {difference}")
            out[name][label] = dict(fine, max_scaled_refinement=difference)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")
