"""Null-cut propagation, particle-number transfer and post-bounce constraint solution."""
import argparse
import json
from math import cos, exp, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


HOLDOUT = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
HANDOFF = "HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json"
CORE = "HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json"
A = .01272
D = .0012
S = .00003
KAPPA = 5500.
DECAY = .5
DRAG = 1.
M2 = .0025
FIELD_ZERO = D + S/2 + sqrt(2*A/M2)
FINISH = 5000.


def first_ray(a0, r0):
    def static_time(r):
        return 1/(1+r*r-a0*a0/(r*r))

    def receiver_time(t):
        x = a0*a0-t*t
        return sqrt(x)/(x-t)

    delay = quad(static_time, r0, a0)[0]
    time = brentq(lambda t: quad(receiver_time, 0, t)[0]-delay, 0., .01, xtol=1e-16)
    a = sqrt(a0*a0-time*time)
    return time, a, -time/a**2


def potential(phi):
    """Return V, V', dust coupling and the integrated logarithmic mass drop."""
    if phi <= D:
        x = phi/D
        return A*x*x*(3-2*x), 6*A*x*(1-x)/D, KAPPA, KAPPA*phi
    if phi < D + S:
        x = (phi-D)/S
        step = x*x*(3-2*x)
        span = S*x**3*(1-x/2)
        f = sqrt(2*A/M2)-span
        return M2*f*f/2, -M2*f*step, KAPPA*(1-step), KAPPA*(phi-span)
    f = FIELD_ZERO-phi
    return M2*f*f/2, -M2*f, 0., KAPPA*(D+S/2)


def trajectory(energy0, omega, couplings, angle, tight):
    a0 = 4.7
    r0 = .999*a0
    mass0 = a0*a0
    end_s = 4*pi/omega
    beta0 = mass0/(4*energy0) + energy0/r0**2
    v0 = sqrt(beta0**2-1-r0**2)
    focus0 = (beta0+v0)/energy0-2/r0**2
    tau1, a1, h1 = first_ray(a0, r0)
    freqs = np.array([omega, 4*omega])
    gvec = np.array(couplings)
    init = [0., r0, focus0, tau1, a1, 1+h1, 0., 0., 0., 0., 0., 0., cos(angle), sin(angle), 0., 0.]

    def local(y):
        s, R, focus, tau, a, W, phi, u, particles, rad_constant = y[:10]
        modes = y[12:]
        energy = energy0*.5*(1+modes@modes)
        plus = energy*(focus+2/R**2)
        minus = (1+R*R)/plus
        beta, v = .5*(plus+minus), .5*(plus-minus)
        mass = 4*energy*(beta-energy/R**2)
        bs, bw = energy*focus, a*W
        V, slope, coupling, exponent = potential(phi)
        B = particles*exp(-exponent)/a**3
        rad = rad_constant/a**4
        density = V+u*u/2+B+rad
        H = W-1-density
        return energy, minus, v, mass, bs, bw, V, slope, coupling, exponent, B, rad, density, H

    def rhs(y, active):
        s, R, focus, tau, a, W, phi, u, particles, rad_constant = y[:10]
        energy, minus, v, mass, bs, bw, V, slope, coupling, exponent, B, rad, density, H = local(y)
        osc = y[12:]
        deriv = np.zeros_like(y)
        power = 0.
        if active:
            signal = gvec@osc[2:]
            power = energy0*.5*signal**2
            deriv[12:14] = bs*freqs*osc[2:]
            deriv[14:] = -bs*(freqs*osc[:2]+.5*gvec*signal)
        flux = 2*power*(bs/bw)**2/a**3
        deriv[:12] = [bs, bs*v, bs*(-R/energy-2*minus/R**3), bw, bw*a*H,
                      bw*(1/a**2-2*mass/a**4-W*(3*u*u+3*B+4*rad)),
                      bw*u, bw*(coupling*B-slope-(3*H+DRAG)*u),
                      bw*(exp(exponent)*a**3*flux-DECAY*particles),
                      bw*a**4*(DRAG*u*u+DECAY*B), 4*power*bs*bs, bw*a**3*flux]
        return deriv

    def cutoff(t,y): return y[0]-end_s
    def crest(t,y): return y[6]-D
    def gate(t,y): return y[6]-(D+S)
    def turn(t,y): return local(y)[-1]
    def expanding(t,y): return local(y)[-1]-.003
    def contact(t,y): return y[4]-y[1]
    def exterior(t,y): return min(y[2], y[5])-1e-7
    for event in (cutoff, crest, gate, turn, expanding, contact, exterior):
        event.direction = -1 if event in (contact, exterior) else 1
        event.terminal = True
    options = dict(method="DOP853", dense_output=True, rtol=1e-13 if tight else 3e-12,
                   atol=2e-15 if tight else 6e-14)

    def advance(t, state, event, step, active=False):
        segment = solve_ivp(lambda z,y: rhs(y,active), (t,t+2.), state, events=(event, contact, exterior),
                            max_step=step/(2 if tight else 1), **options)
        if not segment.success or not len(segment.t_events[0]):
            raise ArithmeticError(f"Failed to reach {event.__name__} before exterior cutoff")
        return segment

    y = init
    t = 0.
    parts = []
    states = {}
    for key, target, step in [("tail",cutoff,.00004),("crest",crest,.00008),
                              ("gate",gate,.000005),("bounce",turn,.01),("expanding",expanding,.01)]:
        segment = advance(t,y,target,step,active=(key=="tail"))
        t, y = segment.t[-1], segment.y[:,-1]
        parts.append(segment)
        states[key] = y

    tail_time = states["tail"][3]
    mass = local(states["tail"])[3]
    min_gap = min_lapse = float("inf")
    max_mass = max_continuity = 0.
    for segment in parts:
        for state in segment.sol(np.linspace(segment.t[0],segment.t[-1],301)).T:
            R, a, loss = state[1], state[4], state[10]
            values = local(state)
            m, density, h = values[3], values[-2], values[-1]
            min_gap = min(min_gap, a-R)
            min_lapse = min(min_lapse, 1+R*R-m/R**2, 1+a*a-m/a**2)
            max_mass = max(max_mass, abs(mass0-loss-m))
            max_continuity = max(max_continuity, abs(h*h+1/a**2-density*(2+density)-m/a**4))
    if min(min_gap,min_lapse)<=0 or max_mass>1e-8 or max_continuity>1e-10:
        raise ArithmeticError(f"Junction error {max_mass}, {max_continuity}, gap {min_gap}, lapse {min_lapse}")

    def snapshot(state):
        _, _, donor_speed, mu, _, _, V, _, _, _, B, rad, density, h = local(state)
        return dict(tau=state[3],elapsed=state[3]-tail_time,a=state[4],H=h,phi=state[6],velocity=state[7],
                    B=B,r=rad,V=V,mu=mu,donor_radius=state[1],donor_speed=donor_speed,
                    received=state[11],density=density)

    records = {name:snapshot(state) for name,state in states.items()}
    later = expansion(records["expanding"],tail_time,options)
    return dict(records, **later, front_time=tau1, min_sampled_gap=min_gap,
                min_sampled_lapse=min_lapse, max_mass_ledger_error=max_mass,
                max_receiver_constraint_error=max_continuity)


def expansion(cut, tail_time, options):
    """Integrate the radius acceleration with an independently evolved H."""
    mu = cut["mu"]
    initial = [log(cut["a"]), cut["H"], FIELD_ZERO-cut["phi"], cut["velocity"],
               log(cut["B"]), sqrt(2*cut["r"])]

    def physical(state):
        n,H,x,u,log_B,j = state
        a,B,r = exp(n),exp(log_B),.5*j*j
        V = M2*x*x/2
        scalar = V+u*u/2
        return a,B,r,V,scalar,scalar+B+r

    def rhs(t, state):
        n,H,x,u,log_B,j = state
        a,B,r,V,scalar,rho = physical(state)
        acceleration = rho*(2+rho)-mu/a**4-(1+rho)*(3*B+3*u*u+4*r)
        return H,acceleration-H*H,-u,M2*x-(3*H+DRAG)*u,-DECAY-3*H,(DECAY*B+DRAG*u*u)/j-2*H*j

    def equality(t, state):
        _,B,r,_,scalar,_ = physical(state)
        return r-B-scalar

    equality.direction = 1
    sol = solve_ivp(rhs, (cut["elapsed"],FINISH),initial,events=equality,**options)
    if not sol.success or len(sol.t_events[0])!=1:
        raise ArithmeticError("No unique crossing to radiation dominance")
    max_error = 0.
    for state in sol.y.T:
        n,H,x,u,log_B,j = state
        a,B,r,V,scalar,rho = physical(state)
        constraint = H*H+1/a**2-mu/a**4-rho*(2+rho)
        max_error = max(max_error,abs(constraint)/(H*H+1/a**2))
        if min(H,x,j)<=0 or FIELD_ZERO-x<D+S:
            raise ArithmeticError("Late evolution left the expanding quadratic branch")
    if max_error>2e-8:
        raise ArithmeticError(f"Loss of late gravitational constraint {max_error}")

    def snapshot(time):
        state = sol.sol(time)
        n,H,x,u,log_B,j = state
        a,B,r,V,scalar,rho = physical(state)
        return dict(tau=time+tail_time,elapsed=time,a=a,H=H,phi=FIELD_ZERO-x,velocity=u,B=B,log_B=log_B,
                    r=r,V=V,density=rho,mu=mu,radiation_fraction=r/rho,expansion_ratio=H*H/(2*r))

    result = dict(equality=snapshot(sol.t_events[0][0]),end=snapshot(FINISH),
                  max_late_scaled_constraint_error=max_error)
    if abs(result["end"]["expansion_ratio"]-1)>.01:
        raise ArithmeticError("Late radiation comparison failed")
    return result


def calculate(research):
    handoff = json.loads((research/HANDOFF).read_bytes())
    omega = json.loads((research/CORE).read_bytes())["omega_high1"]
    rows = [r for r in json.loads((research/HOLDOUT).read_bytes())["rows"]
            if r["grid"]=="oct_mesh" and r["status"]=="upper_radius_limit"]
    if sorted(r["case"] for r in rows)!=["center","half_positive"]:
        raise ValueError("Expected the two archived preparations")
    out = {}
    for row in rows:
        energy = row["U0"]
        if energy!=handoff["retained_energy_unit"]:
            raise ValueError("Inconsistent source energy normalization")
        args = (energy,omega,handoff["high_native_couplings"],row["angle_radians"])
        coarse,fine = (trajectory(*args, tight) for tight in (False,True))
        difference = max(abs(value-coarse[event][key])/max(1.,abs(value))
                         for event,values in fine.items() if isinstance(values,dict) for key,value in values.items())
        if difference>1e-7:
            raise ArithmeticError(f"Null-clock refinement failed {difference}")
        out[row["case"]] = dict(fine,max_scaled_refinement=difference)
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")
