"""Check intrinsic decay of the vacuum-like component on the finite-pulse trajectory."""
import argparse
import json
from math import exp, expm1, log, log1p, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


def horizon_radius(m):
    return sqrt(2*m/(1+sqrt(1+4*m)))


def physical(x, rate, t, tail, mu, gamma):
    a = exp(x)
    v = tail["vacuum_density"]*exp(-gamma*t)
    delta = rate**2+1/a**2-mu/a**4
    e = delta/(sqrt(1+delta)+1)
    return a, v, e-v


def evolve(tail, gamma, floor_ratio, horizon=3000):
    a0, h0, mu, v0, r0 = (tail[k] for k in ("receiver_radius","receiver_H","mass","vacuum_density","source_radius"))
    s_energy = tail["source_energy"]
    rh = horizon_radius(mu)
    if tail["source_speed"]>=0:
        raise ValueError("The exterior continuation assumes a recoiling source")
    initial = (log(a0), h0, log(tail["radiation_constant"]), log(r0-rh))

    def rhs(lam, y):
        t = expm1(lam)
        x, h, c, q = y
        a, vac, rad = physical(x, h, t, tail, mu, gamma)
        e = vac+rad
        # Follow the source event on each receiving ray with constant gap mass.
        r = rh+exp(q)
        beta = mu/(4*s_energy)+s_energy/r**2
        speed = -sqrt(beta**2-1-r**2)
        normal = beta-2*s_energy/r**2
        fac = (r+rh)*(r*r+1+rh*rh)/r**2
        dq = speed*fac/((normal-speed)*a*(1+e+h))
        return np.array([h, 1/a**2-4*(1+e)*rad-2*mu/a**4, gamma*vac*exp(4*x-c), dq])*(1+t)

    def bounce(lam, y):
        return y[1]
    bounce.direction = 1
    def maximum(lam, y):
        return y[1]
    maximum.direction, maximum.terminal = -1, True
    def cut(lam, y):
        return exp(y[0])-floor_ratio*a0
    cut.direction, cut.terminal = -1, True

    def share_event(required):
        def event(lam, y):
            _, vac, rad = physical(y[0],y[1],expm1(lam),tail,mu,gamma)
            return (1-required)*rad - required*vac
        event.direction = 1
        return event

    keys = ["bounce", "maximum", "radius_cut", "radiation_0.5", "radiation_0.99"]
    sol = solve_ivp(rhs, (0., log1p(horizon)), initial, method="DOP853", rtol=3e-13, atol=(3e-14,1e-16,3e-14,1e-14),
                    dense_output=True, max_step=.013, events=(bounce,maximum,cut,share_event(.5),share_event(.99)))
    if not sol.success:
        raise ArithmeticError(sol.message)

    def read(lam):
        x,h,c,q = sol.sol(lam)
        t = expm1(lam)
        a,vac,rad = physical(x,h,t,tail,mu,gamma)
        return dict(t=t, a=a,H=h,V=vac,r=rad,rad_share=rad/(rad+vac),R=rh+exp(q),
                    H_squared_over_linear_radiation=h*h/(2*rad),comoving_conservation_residual=4*x+log(rad)-c)
    sampled = [read(lam) for lam in np.unique(np.r_[sol.t,np.linspace(0.,sol.t[-1],1025)])]
    maxerror = max(abs(z["comoving_conservation_residual"]) for z in sampled)
    margins = dict(gap=min(z["a"]-z["R"] for z in sampled), source_horizon_separation=min(z["R"]-rh for z in sampled),
                   receiving_null_clock=min(z["a"]*(1+z["H"]+z["V"]+z["r"]) for z in sampled),
                   radiation_density=min(z["r"] for z in sampled))
    if maxerror > 1e-8 or min(margins.values())<=0:
        raise ArithmeticError((maxerror,margins))
    return dict(events={k:[read(lam) for lam in loc] for k,loc in zip(keys,sol.t_events,strict=True)},
                samples={str(t):read(log1p(t)) for t in (100,300,400,500,1000,1500,3000) if log1p(t)<=sol.t[-1]},
                endpoint=read(sol.t[-1]),max_log_comoving_error=maxerror,min_sampled_margins=margins)


def bounds_at_cut(cut, mass, gamma):
    a,r,v = (cut[k] for k in ("a","r","V"))
    e = v+r
    c = r*a**4
    h_upper = sqrt(e*(2+e)+mass/a**4)
    if cut["H"]<=0 or gamma<=4*h_upper:
        raise ArithmeticError("Continuation requires expansion and sufficiently rapid relative decay")
    # Restrict to a radius where even the worst-case curvature correction is at most 1%.
    radius = .1*sqrt(2*c)
    positive = v/r + .5*e*(1+v/r) + mass/(2*c)
    if radius<=a or positive>=.01:
        raise ArithmeticError("No 1%-accuracy expansion interval guaranteed by this cut")
    total_upper = c + v*a**4*gamma/(gamma-4*h_upper)
    minimum_maximum = sqrt(2*c+mass)
    maximum_maximum = sqrt(2*total_upper+mass+(total_upper/minimum_maximum**2)**2)
    largest_acceleration = -2*(1-v/r)*c/maximum_maximum**3
    if largest_acceleration >= 0:
        raise ArithmeticError("Cannot infer finite recollapse at this cut")
    return dict(initial_radius=a,initial_radiation_constant=c,positive_fractional_corrections_upper=positive,
                curvature_relative_upper=.01,radiation_share_lower=r/(v+r),
                four_H_upper=4*h_upper, decay_rate=gamma, certified_radius=radius,
                guaranteed_radius_factor=radius/a,guaranteed_efolds=log(radius/a),
                minimum_possible_turnaround_radius=minimum_maximum,maximum_possible_turnaround_radius=maximum_maximum,
                total_comoving_upper=total_upper,acceleration_upper=largest_acceleration)


def cases(tail, rates, floor_ratio, starts):
    runs = {label: evolve(tail, gamma, floor_ratio) for label,gamma in zip(("slow","intermediate","fast"),rates,strict=True)}
    slow,mid,fast = [runs[k]["events"] for k in ("slow","intermediate","fast")]
    if not (slow["bounce"] and slow["radiation_0.99"] and not slow["maximum"] and
            mid["bounce"] and mid["maximum"] and not mid["radiation_0.5"] and
            fast["radius_cut"] and not fast["bounce"]):
        raise ArithmeticError("Unexpected order of the physical events")
    late = runs["slow"]["samples"]
    validation = {str(t): bounds_at_cut(late[str(t)],tail["mass"],rates[0]) for t in starts}
    if late["3000"]["a"] > validation[str(starts[0])]["certified_radius"]:
        raise ArithmeticError("Direct trajectory escaped the first analytic radiation interval")
    return dict(cases=runs,late_bounds=validation,efolds_first_cut_to_3000=log(late["3000"]["a"]/late[str(starts[0])]["a"]))


def convert_tail(state):
    r = state["R"] if "R" in state else state["donor_r"]
    v = state["v"] if "v" in state else state["donor_v"]
    mu = state["mu"]
    energy = mu/(2*(sqrt(1+r*r+v*v)+sqrt(1+r*r-mu/r**2+v*v)))
    return dict(source_radius=r,source_speed=v,mass=mu,source_energy=energy,receiver_radius=state["a"],
                receiver_H=state["H"],vacuum_density=state["vacuum"],radiation_constant=state["radiation"]*state["a"]**4)


def compare_continuous(primary):
    """Check the runs where natural decay begins as soon as the first energy arrives."""
    for name, gamma, floor in (("compact",.05,.8),("calibrated",.012,.92)):
        run = primary[name]
        tail = convert_tail(run["tail"])
        end = run["end"]
        cross = evolve(tail, gamma, floor, horizon=end["t"])
        for field in ("a","H"):
            if abs(cross["endpoint"][field]/end[field]-1)>1e-6:
                raise ArithmeticError(f"{name} disagrees on the continuous model's final {field}")
        for prop,ref in (("bounce","bounce"),("radiation_0.5","radiation_equals_vacuum")):
            found = cross["events"][prop][0]
            expected = run["events"][ref][0]
            if abs(found["t"]-expected["t"])>2e-5 or abs(found["a"]/expected["a"]-1)>1e-6:
                raise ArithmeticError(f"{name} disagrees on {prop}")
        cert = bounds_at_cut(cross["endpoint"], tail["mass"], gamma)
        print(f'{name} continuous model agrees; guaranteed additional radiation e-folds {cert["guaranteed_efolds"]:.5f}.')


def run(finite, calibrated):
    t=finite["finite"]["0.8"]["tail"]
    state=calibrated["cases"]["center"]["pulse"]["end"]
    native = convert_tail(state)
    return dict(finite=cases(t, (.05,.07,.1), .8, (300,500)),
                calibrated=cases(native, (.012,.015,.02), .92, (1500,3000)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--independent",type=Path,required=True,help="Fresh independent finite-pulse results JSON")
    parser.add_argument("--calibrated",type=Path,required=True,help="Fresh original-energy finite-pulse results JSON")
    parser.add_argument("--continuous",type=Path,help="Compare the separate continuously decaying preparations")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    if args.continuous:
        compare_continuous(json.loads(args.continuous.read_text()))
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(run(json.loads(args.independent.read_text()),json.loads(args.calibrated.read_text())),indent=2,sort_keys=True,allow_nan=False)+"\n")
