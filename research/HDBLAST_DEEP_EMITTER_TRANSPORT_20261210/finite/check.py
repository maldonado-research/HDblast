"""A proper-time integration of two emitting/receiving thin shells linked by outgoing Vaidya rays."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


def lapse(r, mass):
    return 1 + r*r - mass/(r*r)


def launch_cut(radius, wall, gap):
    # u=0 labels the ray emitted at the initial static-time slice.
    delay = quad(lambda r: 1/lapse(r, gap), radius, wall, epsabs=2e-13)[0]
    horizon = math.sqrt((math.sqrt(1+4*gap)-1)/2)
    tau_horizon = math.sqrt(wall**2-horizon**2)

    def elapsed(tau):
        def arrival_slope(t):
            a = math.sqrt(wall*wall-t*t)
            return a/(a*a-t)
        return quad(arrival_slope, 0, tau, epsabs=2e-13)[0]
    tau = brentq(lambda t: elapsed(t)-delay, 0., .99999*tau_horizon, xtol=5e-15)
    a = math.sqrt(wall*wall-tau*tau)
    h = -tau/(a*a)
    return dict(r_star_distance=delay, tau=tau, a=a, H=h, horizon=horizon,
                empty_horizon_tau=tau_horizon)


def run_profile(parent, duration, profile, *, samples=256, tight=False, include_trace=False):
    """Evolve a proper-time source history; profile(s) gives remaining proper energy and local positive power."""
    if duration <= 0 or samples < 1:
        raise ValueError("Positive duration and at least one interval required")
    ref = parent['separate_emitter']
    r0, u0, gap = (ref[key] for key in ('maximum_untrapped_radius_full_energy',
                                       'energy_per_tube', 'gap_mass'))
    arrival = launch_cut(r0, ref['wall_radius'], gap)
    if not math.isclose(profile(0.)[0], u0, rel_tol=5e-12):
        raise ValueError("Initial energy must equal the unchanged gravitational launch energy")
    # z is the normalized proper emission time. A Vaidya null cut connects r(s) to a(tau).
    def local(z, y):
        r, v, mass, a, h, e = y[:6]
        proper_time = min(duration,max(0.,z*duration))
        rest,power = profile(proper_time)
        if not (math.isfinite(rest) and math.isfinite(power) and rest>0 and power>=0):
            raise ValueError("Timelike source requires finite positive rest energy and nonnegative luminosity")
        beta_inner = math.sqrt(1+r*r+v*v)
        beta_gap = beta_inner-2*rest/(r*r)
        bs = beta_gap+v
        bw = a*(1+e+h)
        ratio = bs/bw
        flux = 2*power*ratio**2/a**3
        return rest, power, beta_inner, beta_gap, bs, bw, ratio, flux

    def rhs(z, y):
        r, v, mass, a, h, e = y[:6]
        rest, power, beta_i, beta_g, bs, bw, ratio, flux = local(z, y)
        dt = duration/ratio
        da = a*h*dt
        return (v*duration, (-r-2*rest*beta_i/r**3-beta_i*power/rest)*duration,
                -4*power*bs*duration, da,
                (1/a**2-4*(1+e)*e-2*mass/a**4-flux)*dt,
                (-4*h*e+flux)*dt, dt, duration/bs,
                2*power*ratio*duration, flux*dt, -a**3*h*e*dt,
                (1/a**2-4*(1+e)*e-2*mass/a**4)*dt,
                2*power*ratio*a*duration)
    initial = [r0,0.,gap,arrival['a'],arrival['H'],0.,arrival['tau'],0.,0.,0.,0.,0.,0.]
    def source_horizon(z, y):
        return lapse(y[0],y[2])
    def receiver_horizon(z, y):
        return lapse(y[3],y[2])
    def crossing(z, y):
        return y[3]-y[0]
    # Retarded coordinates diverge at a future horizon; catch a possible Jacobian
    # loss before the RHS becomes singular and distinguish it from shell contact.
    def chart_edge(z, y):
        _, _, _, _, bs, bw, _, _ = local(z, y)
        return min(bs,bw)-1e-6
    events = (source_horizon,receiver_horizon,crossing,chart_edge)
    for event in events:
        event.terminal = True
        event.direction = -1
    sol = solve_ivp(rhs,(0.,1.),initial,events=events,method='DOP853',
                    rtol=4e-13 if tight else 2e-11,atol=1e-14 if tight else 8e-13,
                    dense_output=True,max_step=1/(64 if tight else 20))
    if not sol.success:
        raise ArithmeticError(sol.message)
    names = ('source_horizon','receiver_horizon','shell_crossing','near_null_chart_edge')
    status = next((name for name,hits in zip(names,sol.t_events) if len(hits)), 'pulse_complete')
    end = float(sol.t[-1])
    grid = np.linspace(0,end,samples+1)
    r,v,mass,a,h,e,tau,retarded,absorbed,impulse,work,background,weighted = sol.sol(grid)
    rest,power,beta_i,beta_g,bs,bw,ratio,flux = np.asarray([local(z,y) for z,y in zip(grid,sol.sol(grid).T)]).T
    mu_source = 4*rest*beta_i-4*rest**2/r**2
    mu_wall = a**4*(h**2+1/a**2-e*(2+e))
    energy = a**3*e
    horizon_errors = np.maximum(0.,-np.minimum(lapse(r,mass),lapse(a,mass)))
    errors = dict(source_mass=float(max(abs(mass-mu_source))),wall_mass=float(max(abs(mass-mu_wall))),
                  signed_source=float(max(abs(beta_g**2-v*v-lapse(r,mass)))),
                  comoving_energy=float(max(abs(energy-absorbed-work))),
                  radiation_constant=float(max(abs(a**4*e-weighted))),
                  H_integral=float(max(abs(h-arrival['H']-background+impulse))))
    if max(errors.values())>2e-8 or min(rest)<=0 or min(beta_g)<=0 or max(horizon_errors)>1e-8:
        raise ArithmeticError(f"Failed shell consistency checks {errors}")
    end_r,end_a,end_e = r[-1],a[-1],e[-1]
    wall_absorbed_fraction = None if u0==rest[-1] else absorbed[-1]/(2*(u0-rest[-1]))
    record = dict(status=status,elapsed_duration_fraction=end,
                  duration=duration,source_tau=end*duration,arrival=arrival,
                  end=dict(r=end_r,v=v[-1],mu=mass[-1],a=end_a,H=h[-1],e=end_e,tau=tau[-1],u=retarded[-1],
                           source_rest_energy=rest[-1],source_energy_emitted_per_copy=u0-rest[-1],
                           wall_absorbed_energy=absorbed[-1],wall_comoving_energy=energy[-1],
                           wall_compression_work=work[-1],wall_impulse=impulse[-1],wall_smooth_H_change=background[-1],
                           mu_wall_reconstructed=mu_wall[-1],wall_radiation_constant=weighted[-1]),
                  received_over_total_emitted=wall_absorbed_fraction,redshift_first=ratio[0],redshift_last=ratio[-1],
                  min_source_lapse=float(min(lapse(r,mass))), min_wall_lapse=float(min(lapse(a,mass))),
                  min_radial_separation=float(min(a-r)),min_mass=float(min(mass)),max_flux=float(max(flux)),
                  min_outgoing_jacobian=float(min(min(bs),min(bw))),errors=errors)
    if include_trace:
        record['trace']=[dict(z=z,r=r[i],a=a[i],H=h[i],e=e[i],redshift=ratio[i],emitted_fraction=(u0-rest[i])/u0,
                              source_tau=z*duration,receiver_tau=tau[i],mu=mass[i],received=absorbed[i])
                         for i,z in enumerate(grid)]
    return record


def pulse_profile(energy, fraction, duration):
    def profile(s):
        x = s/duration
        # Evaluate both polynomial tails without near-one cancellation.
        d = min(x, 1-x)
        phi = d**4*(35+d*(-84+d*(70-20*d)))
        cumulative = phi if x <= .5 else 1-phi
        return (energy*(1-fraction*cumulative),
                fraction*energy*140*x**3*(1-x)**3/duration)

    return profile


def integrate(parent, omega, fraction, periods, samples=256, tight=False, include_trace=False):
    if not 0 <= fraction < 1 or periods <= 0:
        raise ValueError("The timelike dust law needs positive residual rest mass and positive duration")
    energy = parent['separate_emitter']['energy_per_tube']
    duration = periods*2*math.pi/omega

    profile = pulse_profile(energy, fraction, duration)
    result = run_profile(parent,duration,profile,samples=samples,tight=tight,include_trace=include_trace)
    result.update(fraction=fraction,periods=periods)
    if include_trace:
        result['trace'] = result['trace'][::8]
    return result


def source_margin(ref, omega, fraction, periods):
    """Advance the source alone on its own regular clock through its first exterior marginal sphere."""
    r0 = ref['maximum_untrapped_radius_full_energy']
    u0 = ref['energy_per_tube']
    duration = 2*math.pi*periods/omega
    profile = pulse_profile(u0, fraction, duration)
    b0 = math.sqrt(1+r0*r0)/u0-2/(r0*r0)
    def rhs(z,y):
        r,b = y
        energy,_ = profile(z*duration)
        ell = b+2/r**2
        v = .5*(energy*ell - (1+r*r)/(energy*ell))
        db = -(r+2*(1+r*r)/(ell*r**3))/energy
        return [duration*v, duration*db]
    def zero(z,y):
        return y[1]
    zero.direction = -1.
    zero.terminal = True
    sol = solve_ivp(rhs,(0.,1.),[r0,b0],events=zero,rtol=3e-12,atol=1e-14,max_step=.02,method='DOP853')
    if not sol.success:
        raise ArithmeticError(sol.message)
    z = sol.t[-1]
    r,b = sol.y[:,-1]
    energy,_ = profile(z*duration)
    ell = b+2/r**2
    v = .5*(energy*ell - (1+r*r)/(energy*ell))
    beta_inner = math.sqrt(1+r*r+v*v)
    beta_gap = beta_inner-2*energy/r**2
    mass = 4*energy*(beta_inner-energy/r**2)
    hit = bool(len(sol.t_events[0]))
    if (min(sol.y[0])<=0 or beta_gap<=0 or np.any(np.diff(sol.y[1])>=0) or
        abs(beta_gap+v-energy*b)>2e-11 or (hit and abs(lapse(r,mass))>2e-10)):
        raise ArithmeticError('Monotone source exterior check failed')
    return dict(status='first_marginal_sphere' if hit else 'pulse_complete',
                elapsed_duration_fraction=z,source_tau=duration*z,source_r=r,source_v=v,
                remaining_energy=energy,remaining_pulse_energy=energy-u0*(1-fraction),
                mass_on_last_cut=mass,b=b,source_lapse=lapse(r,mass),initial_b=b0)


def calculate(parent, omega):
    runs = {}
    for periods in (1,4,8):
        for fraction in (0.,.01,.1,.5,.9):
            key=f'N{periods}_f{fraction:g}'
            runs[key]=integrate(parent,omega,fraction,periods,include_trace=(periods==8))
            fine=integrate(parent,omega,fraction,periods,tight=True)
            diffs={k:float(abs(v-fine['end'][k])) for k,v in runs[key]['end'].items()}
            if fine['status'] != runs[key]['status'] or max(diffs.values())>2e-8:
                raise ArithmeticError('Refined integration disagrees on '+key)
            runs[key]['refinement_max_endpoint_difference']=max(diffs.values())
    high_release = {}
    for periods in (1,4,8):
        case = integrate(parent,omega,.99,periods,tight=True)
        independent = source_margin(parent['separate_emitter'],omega,.99,periods)
        if periods==1:
            if (case['status']!='pulse_complete' or independent['status']!='pulse_complete'
                    or abs(case['end']['mu']-independent['mass_on_last_cut'])>2e-8):
                raise ArithmeticError('Short 99% train failed its independent source check')
        elif (case['status'] != 'near_null_chart_edge' or independent['status']!='first_marginal_sphere'
              or not (0 < independent['source_tau']-case['source_tau'] < 1e-5)):
            raise ArithmeticError('Near-horizon cutoff failed its independent source check')
        high_release[f'N{periods}_f0.99']=dict(receiver=case,source=independent)
    if any(row['status']!='pulse_complete' or row['end']['H']>=0 or row['min_mass']<=0 for row in runs.values()):
        raise ArithmeticError('Nominal trajectory did not retain the physical exterior through the pulse tail')
    return dict(omega=omega,cases=runs,exterior_window=high_release)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--research',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    ref=args.research/'HDBLAST_GRAVITATING_PREPARATION_20261204'
    records=calculate(json.loads((ref/'constraints/results.json').read_text()),
                      json.loads((ref/'core/results.json').read_text())['omega_high1'])
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(records,sort_keys=True,indent=2,allow_nan=False)+'\n')
