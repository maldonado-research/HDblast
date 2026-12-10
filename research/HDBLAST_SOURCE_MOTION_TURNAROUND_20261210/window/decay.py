"""Postpulse energy transfer from vacuum-like surface matter to radiation."""
import argparse
import json
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp


def evolve(a, H, V, r, mu, gamma, duration=500.0, *, drift_control=False,
           stop_radius=None, sample_times=(), radiation_targets=(.5, .9, .99),
           include_history=False):
    """Return proper-time event and conservation diagnostics from a finite tail.

    V and r are densities above tension. The exterior stays static after the
    pulse. The two coordinate choices deliberately evolve different states.
    """
    if min(a, duration) <= 0 or min(V,r,gamma,mu) < 0 or V+r <= 0 or H >= 0:
        raise ValueError("Expected a contracting state with nonnegative matter and rates")
    e0 = V+r
    if abs(H*H - (2*e0 + e0*e0 + mu/a**4 - a**-2)) > 1e-8:
        raise ValueError("Initial densities, radius, H and bulk mass violate the constraint")
    if stop_radius is None:
        stop_radius = .8*a
    if not 0 < stop_radius < a:
        raise ValueError("The diagnostic lower radius must lie below the starting shell")
    if any(fraction <= 0 or fraction >= 1 for fraction in radiation_targets):
        raise ValueError("Radiation fraction milestones must lie in (0,1)")

    # Primary solver evolves ln a, H and r with exact V(t).
    # Alternative solver evolves a, da/dt, V and J=r (a/a0)^4.
    def physical(t, y):
        if drift_control:
            radius, speed, vacuum, J = y
            rate = speed/radius
            radiation = J*(a/radius)**4
        else:
            radius, rate = exp(y[0]), y[1]
            vacuum, radiation = V*exp(-gamma*t), y[2]
        return radius, rate, vacuum, radiation

    def rhs(t, y):
        radius, rate, vacuum, radiation = physical(t, y)
        inv2 = 1/radius**2
        pump = gamma*vacuum
        if drift_control:
            acceleration = (vacuum*(2+vacuum) - 2*(1+vacuum)*radiation
                            - 3*radiation*radiation - mu*inv2*inv2)
            return (y[1], radius*acceleration, -pump, pump*(radius/a)**4)
        return (rate, inv2 - 4*(1+vacuum+radiation)*radiation - 2*mu*inv2*inv2,
                pump - 4*rate*radiation)

    def bounce(t,y):
        return physical(t,y)[1]

    def maximum(t,y):
        return physical(t,y)[1]

    def lower_cut(t,y):
        return physical(t,y)[0] - stop_radius

    bounce.direction = 1
    maximum.direction, maximum.terminal = -1, True
    lower_cut.direction, lower_cut.terminal = -1, True
    events = {"bounce":bounce, "maximum":maximum, "radius_cut":lower_cut}
    for fraction in radiation_targets:
        def target(t,y, *, fraction=fraction):
            _,_,vac,rad = physical(t,y)
            return (1-fraction)*rad - fraction*vac
        target.direction = 1
        events[f"radiation_{fraction:g}"] = target

    initial = (a,a*H,V,r) if drift_control else (log(a),H,r)
    # A very small absolute tolerance is important for an exponentially
    # decaying V during the late radiation interval.
    atol = (3e-14,2e-14,4e-20,4e-17) if drift_control else (3e-14,1e-16,4e-19)
    sol = solve_ivp(rhs, (0,duration), initial, method="DOP853", atol=atol,
                    rtol=1.5e-13, max_step=1.5 if duration > 70 else 0.075, dense_output=True,
                    events=list(events.values()))
    if not sol.success:
        raise ArithmeticError(sol.message)

    def record(t):
        radius, rate, vacuum, radiation = physical(t, sol.sol(t))
        e = vacuum+radiation
        geom = mu/radius**4
        return dict(t=float(t), a=float(radius), H=float(rate), V=float(vacuum),
                    r=float(radiation), rad_share=float(radiation/e),
                    H_squared_over_linear_radiation=float(rate*rate/(2*radiation)) if radiation else None,
                    curvature_over_linear_radiation=float(1/(2*radiation*radius**2)) if radiation else None,
                    bulk_over_linear_radiation=float(geom/(2*radiation)) if radiation else None,
                    constraint_error=float(rate*rate - (e*(2+e)+geom-1/radius**2)))

    event_report = {name:[record(t) for t in times]
                    for name,times in zip(events,sol.t_events,strict=True)}
    grid = np.unique(np.r_[np.linspace(0,sol.t[-1],521),sol.t])
    states = [record(t) for t in grid]
    def scale(row):
        return (row["H"]**2 + 1/row["a"]**2 + row["V"] + row["r"]
                + mu/row["a"]**4)
    end = record(sol.t[-1])
    # The clock integral independently audits comoving radiation from the
    # initial state plus decay. Scale by the final a^4 r for numerical range.
    def normalized_injection(t):
        radius, _, vacuum, _ = physical(t,sol.sol(t))
        return gamma*vacuum*(radius/end["a"])**4/end["r"]
    integral = quad(normalized_injection,0,sol.t[-1],epsabs=5e-12,epsrel=5e-12)[0]
    surviving_share = (a/end["a"])**4*r/end["r"]
    ledger = dict(initial_comoving_share=surviving_share,
                  integrated_decay_share=integral, relative_closure=integral+surviving_share-1)
    assert abs(ledger["relative_closure"]) < 2e-8
    history = {}
    if include_history and not drift_control:
        times = np.expm1(np.linspace(0,np.log1p(sol.t[-1]),161))
        points = [record(t) for t in times]
        history = {key:[row[key] for row in points] for key in ("t","a","H","V","r")}
    return dict(events=event_report, end=end, comoving_radiation=ledger, history=history,
                samples={str(t):record(t) for t in sample_times if 0<=t<=sol.t[-1]},
                max_constraint_residual=max(abs(row["constraint_error"]) for row in states),
                max_scaled_constraint_residual=max(abs(row["constraint_error"])/scale(row)
                                                   for row in states))


def compare(a, H, vacuum, radiation, mu, gamma, **kwargs):
    args = a,H,vacuum,radiation,mu,gamma
    primary = evolve(*args, **kwargs)
    alternative = evolve(*args, drift_control=True, **kwargs)
    pairs = [(primary["end"],alternative["end"])]
    pairs += [(primary["samples"][t],alternative["samples"][t]) for t in primary["samples"]]
    for key, values in primary["events"].items():
        other = alternative["events"][key]
        if len(values) != len(other):
            raise AssertionError(f"Event count differs at {key}")
        pairs.extend(zip(values,other,strict=True))
    max_rel = max(abs(u["a"]-v["a"])/u["a"] for u,v in pairs)
    time_diff = max(abs(u["t"]-v["t"]) for u,v in pairs)
    share_diff = max(abs(u["rad_share"]-v["rad_share"]) for u,v in pairs)
    assert max_rel < 1.2e-6 and time_diff < 1e-5 and share_diff < 1e-7
    assert max(primary["max_scaled_constraint_residual"],
               alternative["max_scaled_constraint_residual"]) < 6e-7
    primary["alternative_check"] = dict(max_relative_radius_difference=max_rel,
                                        max_event_time_difference=time_diff,
                                        max_fraction_difference=share_diff,
                                        max_scaled_constraint_residual=alternative["max_scaled_constraint_residual"])
    return primary


def radiation_window(first, last, gamma, mu):
    """Analytic bounds along the expanding branch of the effective model."""
    a, r, V = (first[key] for key in ("a","r","V"))
    e = r+V
    expansion_upper = sqrt(e*(2+e) + mu/a**4)
    assert 4*expansion_upper < gamma and first["H"] > 0
    # At any expansion past the anchor, density decays, C=a^4 r grows,
    # and V/r decreases if Gamma>4H. Curvature/(2r) can grow at most as a^2.
    curvature_initial = 1/(2*r*a*a)
    curvature_cap = .01
    log_extension = .5*log(curvature_cap/curvature_initial)
    bulk_cap = mu/(2*r*a**4)
    vacuum_cap = V/r
    quadratic_cap = (1+vacuum_cap)*e/2
    positive_cap = bulk_cap + vacuum_cap + quadratic_cap
    assert positive_cap < .1 and 1/(1+vacuum_cap) > .9
    measured_efolds = log(last["a"]/a)
    assert 0 < measured_efolds < log_extension
    return dict(start=first["t"], end=last["t"], duration=last["t"]-first["t"],
                measured_efolds=measured_efolds, guaranteed_efolds_from_start=log_extension,
                minimum_local_radiation_share=1/(1+vacuum_cap),
                max_bulk_over_linear_radiation=bulk_cap,
                max_quadratic_over_linear_radiation=quadratic_cap,
                max_vacuum_over_linear_radiation=vacuum_cap,
                max_curvature_over_linear_radiation_to_last=curvature_initial*exp(2*measured_efolds),
                max_curvature_over_linear_radiation_for_guarantee=curvature_cap,
                minimum_H_squared_over_linear_radiation=1-curvature_cap,
                maximum_H_squared_over_linear_radiation=1+positive_cap,
                four_times_H_bound=4*expansion_upper)


def source_order(tail, floor):
    a, H, V, r, mu, R, v = (tail[key] for key in ("a","H","V","r","mu","R","v"))
    C=(V+r)*a**4
    square_speed_bound = (2*C+mu)/floor**2 + C*C/floor**6 - 1
    assert R < a and v < 0 and 0 <= square_speed_bound < v*v
    assert 1+floor**2-mu/floor**2 > 0 and H<0
    return dict(floor=floor, maximum_wall_inward_speed=sqrt(square_speed_bound),
                source_inward_speed=-v, gap_f_at_floor=1+floor**2-mu/floor**2)


def cases(tail, rates, window_start, window_end, floor):
    a,H,V,r,mu = (tail[key] for key in ("a","H","V","r","mu"))
    result = dict(tail=tail, source_order=source_order(tail,floor), cases={})
    for label,gamma in rates.items():
        slow = label=="slow"
        data = compare(a,H,V,r,mu,gamma, duration=window_end if slow else 70,
                       stop_radius=floor, sample_times=(window_start,window_end) if slow else (),
                       include_history=slow)
        events = data["events"]
        if slow:
            assert events["bounce"] and not events["maximum"] and not events["radius_cut"]
            assert events["radiation_0.5"][0]["H"] > 0 and events["radiation_0.99"][0]["H"] > 0
            data["radiation_window"] = radiation_window(data["samples"][str(window_start)],
                                                        data["end"],gamma,mu)
        elif label=="intermediate":
            assert events["bounce"] and events["maximum"] and not events["radiation_0.5"]
        else:
            assert not events["bounce"] and events["radius_cut"]
        result["cases"][label] = {"gamma":gamma,**data}
    return result


def run(moving, calibrated):
    moving_state = json.loads(moving.read_text())["cases"]["0.8"]["tail"]
    source_state = json.loads(calibrated.read_text())["cases"]["center"]["pulse"]["end"]
    def unpack(state, mass, source_radius, source_speed):
        return dict(a=state["a"],H=state["H"],V=state["vacuum"],r=state["radiation"],
                    mu=state[mass],R=state[source_radius],v=state[source_speed],
                    receiver_proper_time=state["tau"])
    short = unpack(moving_state,"mass","R","v")
    native = unpack(source_state,"mu","donor_r","donor_v")
    return {"finite":cases(short,dict(slow=.05,intermediate=.07,fast=.1),300,3000,.8*short["a"]),
            "calibrated":cases(native,dict(slow=.012,intermediate=.015,fast=.02),1000,3000,.92*native["a"])}


if __name__ == "__main__":
    here=Path(__file__).resolve().parent
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=here/"decay-results.json")
    parser.add_argument("--moving",type=Path,default=here.parent/"moving/results.json")
    parser.add_argument("--calibrated",type=Path,default=here.parent/"calibrated/results.json")
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(args.moving,args.calibrated),indent=2,sort_keys=True)+"\n")
