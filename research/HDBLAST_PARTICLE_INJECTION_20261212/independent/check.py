"""Independent null-clock solver for carrier-limited isotropic injection."""
import argparse
import json
from math import cos, exp, hypot, pi, sin, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp


REFERENCE = "HDBLAST_PULSE_STORAGE_20261212/independent/check.py"
A0 = 4.7


def trajectory(reference, energy0, omega, couplings, angle, q, ratio, tight):
    potential = reference["potential"]
    decay, drag = reference["DECAY"], reference["DRAG"]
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
    # Source clock, radius, focusing, receiver clock, radius, W, field, field speed,
    # particle count, radiation constant, mass loss, received, rejected, oscillator.
    init = [0.,r0,focus0,tau1,a1,1+h1,0.,0.,0.,0.,0.,0.,0.,cos(angle),sin(angle),0.,0.]

    def local(y):
        s, R, focus, tau, a, W, phi, u, particles, rad_constant = y[:10]
        modes = y[13:]
        energy = energy0*.5*(1+modes@modes)
        plus = energy*(focus+2/R**2)
        minus = (1+R*R)/plus
        beta, v = .5*(plus+minus), .5*(plus-minus)
        mass = 4*energy*(beta-energy/R**2)
        bs, bw = energy*focus, a*W
        V, slope, coupling, exponent = potential(phi)
        momentum = q*A0/a
        particle_energy = hypot(exp(-exponent), momentum)
        k = ratio*particle_energy*bw/bs
        b = (momentum/particle_energy)**2
        B = particles*particle_energy/a**3
        rad = rad_constant/a**4
        density = V+u*u/2+B+rad
        H = W-1-density
        return energy,minus,v,mass,bs,bw,V,slope,coupling,particle_energy,b,B,rad,density,H,k

    def rhs(y, active, allowed):
        s, R, focus, tau, a, W, phi, u, particles, rad_constant = y[:10]
        energy,minus,v,mass,bs,bw,V,slope,coupling,particle_energy,b,B,rad,density,H,k = local(y)
        osc = y[13:]
        deriv = np.zeros_like(y)
        power = 0.
        if active:
            signal = gvec@osc[2:]
            power = energy0*.5*signal**2
            deriv[13:15] = bs*freqs*osc[2:]
            deriv[15:] = -bs*(freqs*osc[:2]+.5*gvec*signal)
        flux = 2*power*(bs/bw)**2/a**3
        injection = flux if allowed else 0.
        rejected = flux-injection
        deriv[:13] = [bs,bs*v,bs*(-R/energy-2*minus/R**3),bw,bw*a*H,
                      bw*(1/a**2-2*mass/a**4-W*(3*u*u+(3+b)*B+4*rad)),
                      bw*u,bw*(coupling*(1-b)*B-slope-(3*H+drag)*u),
                      bw*(a**3*injection/particle_energy-decay*particles),
                      bw*a**4*(drag*u*u+decay*B+rejected),4*power*bs*bs,
                      bw*a**3*flux,bw*a**3*rejected]
        return deriv

    def cutoff(t,y): return y[0]-end_s
    def low(t,y): return local(y)[-1]-1
    def high(t,y): return local(y)[-1]-4
    def crest(t,y): return y[6]-width
    def gate(t,y): return y[6]-(width+shoulder)
    def reverse(t,y): return y[7]
    def turn(t,y): return local(y)[-2]
    def finish(t,y): return y[3]-tail_time-25
    def contact(t,y): return y[4]-y[1]
    def exterior(t,y): return min(y[2],y[5])-1e-10
    def small(t,y): return y[4]-4.1
    def maximum(t,y): return local(y)[-2]
    for event in (cutoff,low,high,crest,gate,reverse,turn,finish,contact,exterior,small,maximum):
        event.direction = -1 if event in (contact,exterior,reverse,small,maximum) else 1
        event.terminal = True
    options = dict(method="DOP853",dense_output=True,rtol=2e-13 if tight else 3e-12,
                   atol=2e-15 if tight else 4e-14)

    def advance(t, state, targets, step, active=False, allowed=False):
        events = (*targets,contact,exterior)
        segment = solve_ivp(lambda z,y: rhs(y,active,allowed),(t,t+8.),state,
                            events=events,max_step=step/(2 if tight else 1),**options)
        hits = [event for event,times in zip(events,segment.t_events) if len(times)]
        if not segment.success or len(hits)!=1 or hits[0] not in targets:
            raise ArithmeticError(f"Unresolved end of {targets[0].__name__}: {segment.message}, {hits}")
        return segment,hits[0]

    y = np.array(init)
    t = 0.
    parts = []
    states = {}
    switches = []
    allowed = 1<local(y)[-1]<4
    if not allowed:
        raise ArithmeticError("Expected admissible initial ray")
    while True:
        # Swap the crossing directions after each transition to exclude the root at restart.
        low.direction,high.direction = (-1,1) if allowed else (1,-1)
        segment,hit = advance(t,y,(cutoff,low,high),.000012,True,allowed)
        t,y = segment.t[-1],segment.y[:,-1]
        parts.append(segment)
        required = np.array([local(state)[-1] for state in segment.sol(np.linspace(segment.t[0],t,501)).T])
        if allowed and (min(required)<1-1e-10 or max(required)>4+1e-10):
            raise ArithmeticError("Carrier out of band on an accepted interval")
        if not allowed and np.any((required>1+1e-10)&(required<4-1e-10)):
            raise ArithmeticError("Carrier in band on a rejected interval")
        if hit==cutoff:
            states["tail"] = y
            break
        allowed = not allowed
        switches.append(dict(s=y[0],tau=y[3],k=local(y)[-1],received=y[11],allowed_after=allowed))
        if len(switches)>20:
            raise ArithmeticError("Unresolved switching pattern")
    tail_time = y[3]
    for targets, step in [((crest,reverse),.00008),((gate,reverse),.000005),
                          ((turn,small,finish),.01),((finish,maximum),.01)]:
        segment,hit = advance(t,y,targets,step)
        t,y=segment.t[-1],segment.y[:,-1]
        parts.append(segment)
        key = "bounce" if hit==turn else hit.__name__
        states[key]=y
        if hit in (reverse,small,finish,maximum):
            break

    min_gap=min_lapse=float("inf")
    max_mass=max_constraint=0.
    for segment in parts:
        for state in segment.sol(np.linspace(segment.t[0],segment.t[-1],250)).T:
            R,a,loss = state[1],state[4],state[10]
            values = local(state)
            m,density,h = values[3],values[-3],values[-2]
            min_gap = min(min_gap,a-R)
            min_lapse = min(min_lapse,1+R*R-m/R**2,1+a*a-m/a**2)
            max_mass = max(max_mass,abs(mu0-loss-m))
            max_constraint = max(max_constraint,abs(h*h+1/a**2-density*(2+density)-m/a**4))
    if min(min_gap,min_lapse)<=0 or max_mass>1e-8 or max_constraint>1e-9:
        raise ArithmeticError(f"Junction error {max_mass}, {max_constraint}, gap {min_gap}, lapse {min_lapse}")

    def snapshot(state):
        energy,minus,v,mu,bs,bw,V,slope,coupling,particle_energy,b,B,rad,density,h,k=local(state)
        return dict(tau=state[3],elapsed=state[3]-tail_time,a=state[4],H=h,phi=state[6],velocity=state[7],
                    B=B,b=b,r=rad,V=V,mu=mu,donor_radius=state[1],donor_speed=v,
                    received=state[11],density=density,comoving_number=state[8])

    records = {name:snapshot(state) for name,state in states.items()}
    return dict(records,front_time=tau1,min_sampled_gap=min_gap,min_sampled_lapse=min_lapse,
                max_mass_ledger_error=max_mass,max_receiver_constraint_error=max_constraint,
                switches=switches,missed_fraction=y[12]/y[11],missed=y[12])


def calculate(research):
    reference = runpy.run_path(str(research/REFERENCE))
    handoff = json.loads((research/reference["HANDOFF"]).read_bytes())
    omega = json.loads((research/reference["CORE"]).read_bytes())["omega_high1"]
    rows = [r for r in json.loads((research/reference["HOLDOUT"]).read_bytes())["rows"]
            if r["grid"]=="oct_mesh" and r["status"]=="upper_radius_limit"]
    if sorted(r["case"] for r in rows)!=["center","half_positive"]:
        raise ValueError("Expected the two archived preparations")
    out = {}
    for row in rows:
        energy = row["U0"]
        if energy!=handoff["retained_energy_unit"]:
            raise ValueError("Inconsistent source energy normalization")
        out[row["case"]]={}
        for q,ratio in ((.005,4.18),(.010,4.18),(.015,4.18),(.005,4.2),(.010,4.2),(.015,4.2)):
            args = (reference,energy,omega,handoff["high_native_couplings"],row["angle_radians"],q,ratio)
            coarse,fine = (trajectory(*args,tight) for tight in (False,True))
            if coarse.keys()!=fine.keys() or len(coarse["switches"])!=len(fine["switches"]):
                raise ArithmeticError("Refinement changed switch count or events")
            difference=max(abs(value-coarse[event][key])/max(1.,abs(value))
                         for event,values in fine.items() if isinstance(values,dict) for key,value in values.items())
            missed_error=abs(coarse["missed_fraction"]-fine["missed_fraction"])
            for before,after in zip(coarse["switches"],fine["switches"]):
                if abs(before["s"]-after["s"])>1e-10 or abs(before["k"]-after["k"])>1e-8:
                    raise ArithmeticError("Unresolved injection threshold crossing")
            if difference>1e-7 or missed_error>1e-10:
                raise ArithmeticError(f"Null-clock refinement failed {difference}, {missed_error}")
            out[row["case"]][f"{q:.3f}" if ratio==4.2 else f"{q:.3f}_R4.18"] = dict(fine,max_scaled_refinement=difference,
                                               missed_refinement=missed_error)
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")
