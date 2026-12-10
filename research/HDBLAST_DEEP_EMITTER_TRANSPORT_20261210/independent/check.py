"""Independent retarded transfer using the receiver's clock and a dust-shell rapidity."""
import argparse
import json
from math import cosh, exp, log, pi, sinh, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


PARENT = "HDBLAST_GRAVITATING_PREPARATION_20261204"


def bulk_lapse(a, mu):
    return 1 + a*a - mu/(a*a)


def empty_arrival(source_radius, wall_radius, mass):
    """Both surfaces start at rest on one static slice. Match their outgoing null clocks."""
    gap = quad(lambda r: 1/bulk_lapse(r, mass), source_radius, wall_radius,
               epsrel=5e-14, epsabs=3e-14)[0]
    def vacuum(t):
        a = sqrt(wall_radius**2 - t*t)
        return a, -t/(a*a)
    def null_rate(t):
        a, h = vacuum(t)
        return 1/(a*(1+h))
    horizon = sqrt((sqrt(1+4*mass)-1)/2)
    last_outside = sqrt(wall_radius**2 - horizon*horizon)
    tau = brentq(lambda t: quad(null_rate, 0, t, epsrel=2e-14, epsabs=3e-14)[0]-gap,
                 0., .99999*last_outside, xtol=2e-14)
    a,h = vacuum(tau)
    return tau, a, 1+h, gap


def fractional_release(z):
    z = max(0., min(1., z))
    # Symmetry avoids cancellation in the residual energy in high-efficiency tests.
    y = min(z, 1-z)
    c = y**4*(35+y*(-84+y*(70-20*y)))
    return c if z<=.5 else 1-c


def run(initial, frequency, fraction, periods):
    radius0, e0, wall_radius, mass = (initial[k] for k in ('maximum_untrapped_radius_full_energy',
        'energy_per_tube','wall_radius','gap_mass'))
    t0, a_start, w_start, delay = empty_arrival(radius0, wall_radius, mass)
    duration = periods*2*pi/frequency
    B_start = sqrt(1+radius0**2)-2*e0/radius0**2
    Z_initial = B_start/(a_start*w_start)
    def fields(y):
        s, R, chi, a, w = y[:5]
        x = min(1.,max(0.,s/duration))
        energy = e0*(1-fraction*fractional_release(x))
        power = 140*e0*fraction*x**3*(1-x)**3/duration
        alpha = chi + log(energy/e0)
        root = sqrt(1+R*R)
        beta_i = root*cosh(alpha)
        v = root*sinh(alpha)
        beta_o = beta_i-2*energy/R**2
        mass = 4*energy*(beta_i-energy/R**2)
        B = root*exp(alpha)-2*energy/R**2
        redshift = B/(a*w)
        density = ((w-1)**2+(1-mass/a**2)/a**2)/(2*w)
        return energy,power,alpha,beta_i,beta_o,v,mass,B,redshift,density,w-1-density
    def rhs(t,y):
        s,R,chi,a,w=y[:5]
        energy,power,alpha,beta_i,beta_o,v,mu,B,Z,e,h = fields(y)
        # Source losses and receiver work are quadratures, independent of algebraic mu and e.
        return [Z, v*Z, -(R*beta_i/(1+R*R)+2*energy/R**3)*Z,
                h*a, -2*(w-1)**2-1/a**2, 2*power*Z**2, -h*a**3*e,
                2*a*power*Z**2, 4*power*B*Z, Z*power, 1/(a*w), Z*(-R/energy-2*(beta_i-v)/R**3)]
    def emitted(t,y):
        return y[0]-duration
    emitted.terminal=True
    emitted.direction=1.
    def crossing(t,y):
        return y[3]-y[1]
    crossing.terminal=True
    def receiver_horizon(t,y):
        return y[4]-1e-6
    receiver_horizon.terminal=True
    # w=0 would be a singular endpoint for these outgoing ray coordinates.
    y0=(0., radius0,0.,a_start,w_start,0.,0.,0.,0.,0.,0.,0.)
    sol=solve_ivp(rhs,(t0,t0+2.),y0,method='DOP853',rtol=2e-11,atol=4e-14,
                  max_step=duration*.125,events=(emitted,crossing,receiver_horizon),dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    end_time=sol.t[-1]
    y=sol.y[:,-1]
    energy,power,alpha,beta_i,beta_o,v,mu,B,Z,e,h=fields(y)
    s,R,chi,a,w,received,work,radiation,mass_loss,spent,du,_=y
    # Check both constraints and budgets at a fixed common mesh through the pulse.
    maxima=dict(wall_energy=0.,wall_radiation_constant=0.,emitter_energy=0.,mass_loss=0.,null_clock=0.,source_focusing=0.)
    minima=dict(source_f=float('inf'),receiver_f=float('inf'),source_normal=float('inf'),
                source_ray_factor=float('inf'),receiver_ray_factor=float('inf'),gap=float('inf'))
    for yy in sol.sol(np.linspace(t0,end_time,321)).T:
        ss,Rs,cs,aa,ww,D,W,G,M,S,_,focusing=yy
        Es,Ls,al,bi,bo,vs,mm,bs,z,ee,hh=fields(yy)
        for key,value in [('wall_energy',aa**3*ee-D-W),('wall_radiation_constant',aa**4*ee-G),
                          ('emitter_energy',e0-Es-S),('mass_loss',mass-mm-M),
                          ('null_clock',bo+vs-bs),('source_focusing',bs/Es-B_start/e0-focusing)]:
            maxima[key]=max(maxima[key],abs(value))
        for key,value in [('source_f',bulk_lapse(Rs,mm)),('receiver_f',bulk_lapse(aa,mm)),
                          ('source_normal',bo),('source_ray_factor',bs),('receiver_ray_factor',aa*ww),
                          ('gap',aa-Rs)]:
            minima[key]=min(minima[key],value)
        bound = 2*e0*B_start*(1-(Es/e0)**2)
        if mass-mm > bound+3e-10:
            raise ArithmeticError("Mass transfer exceeds the profile-independent recoil bound")
        if z > Z_initial*Es/e0+1e-10 or D>e0*Z_initial*(1-(Es/e0)**2)+1e-10:
            raise ArithmeticError("Benchmark ray energy or integrated fluence exceeds its bound")
    if max(maxima.values())>3e-8 or min(minima.values())<=0.:
        raise ArithmeticError(f'Energy, orientation or exterior domain failure: {maxima} {minima}')
    if not len(sol.t_events[0]):
        raise ArithmeticError(f'Requested pulse tail did not reach receiver: s/T={s/duration}')
    return dict(first_wall_proper_time=t0,first_wall_radius=a_start,first_ray_redshift=
                (sqrt(1+radius0**2)-2*e0/radius0**2)/(a_start*w_start),initial_tortoise_gap=delay,
                source_proper_time=s,source_radius=R,source_speed=v,source_energy=energy,
                last_wall_proper_time=end_time,received_duration=end_time-t0,wall_radius=a,
                wall_H=h,wall_density=e,mu=mu,retarded_duration=du,last_ray_redshift=Z,
                wall_fluence=received,compression_work=work,wall_energy=a**3*e,
                radiation_constant=a**4*e,measured_mean_redshift=received/(2*fraction*e0) if fraction else None,
                max_budget_errors=maxima,sampled_minima=minima,
                mass_loss_bound=2*e0*B_start*fraction*(2-fraction),
                received_energy_bound=e0*Z_initial*fraction*(2-fraction))


def fast_limit(initial, frequency, fraction):
    E = initial['energy_per_tube']
    R = initial['maximum_untrapped_radius_full_energy']
    mass = initial['gap_mass']
    B0 = sqrt(1+R*R)-2*E/R**2
    t0,a0,w0,_ = empty_arrival(R, initial['wall_radius'], mass)
    Z0 = B0/(a0*w0)
    impulse_loss = 2*E*B0*fraction*(2-fraction)
    e_after = impulse_loss/(2*a0**4*w0)
    H_after = w0-1-e_after
    target = dict(mu=mass-impulse_loss, wall_H=H_after, wall_density=e_after,
                  wall_fluence=2*fraction*E*Z0*(1-fraction/2),
                  last_ray_redshift=Z0*(1-fraction), source_speed=sqrt(1+R*R)*sinh(log(1-fraction)))
    records=[]
    for cycles in (1/4,1/16,1/64,1/256):
        result = run(initial,frequency,fraction,cycles)
        errors = {k:abs(result[k]-v) for k,v in target.items()}
        if records and any(not .21 < err/records[-1]['errors'][key] < .30 for key,err in errors.items()):
            raise ArithmeticError('Finite pulse does not approach the short-pulse jump')
        records.append(dict(periods=cycles, errors=errors))
    return dict(fraction=fraction,target=target,refinements=records)


def compare_main(row, case):
    links = {'source_proper_time':case['source_tau'], 'last_ray_redshift':case['redshift_last'],
             'first_ray_redshift':case['redshift_first'], 'first_wall_radius':case['arrival']['a'],
             'first_wall_proper_time':case['arrival']['tau']}
    fields = {'source_radius':'r','source_speed':'v','source_energy':'source_rest_energy',
              'last_wall_proper_time':'tau','wall_radius':'a','wall_H':'H','wall_density':'e',
              'mu':'mu','retarded_duration':'u','wall_fluence':'wall_absorbed_energy',
              'compression_work':'wall_compression_work','wall_energy':'wall_comoving_energy',
              'radiation_constant':'wall_radiation_constant'}
    links.update({k:case['end'][v] for k,v in fields.items()})
    if row['fraction']:
        links['measured_mean_redshift']=case['received_over_total_emitted']
    errors = {key:abs(row[key]-reference) for key,reference in links.items()}
    if max(errors.values())>3e-8 or case['status']!='pulse_complete':
        raise ArithmeticError(f'Direct source-clock and null receiver-clock evolutions disagree {errors}')
    return errors


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--research',type=Path,required=True)
    parser.add_argument('--primary',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    parent = args.research/PARENT
    initial=json.loads((parent/'constraints/results.json').read_text())['separate_emitter']
    frequency=json.loads((parent/'core/results.json').read_text())['omega_high1']
    primary=json.loads(args.primary.read_text())['cases']
    rows=[]
    maximum={}
    for fraction in (0.,.01,.1,.5,.9):
        for periods in (1,4,8):
            row = dict(fraction=fraction,periods=periods,**run(initial,frequency,fraction,periods))
            errors = compare_main(row, primary[f'N{periods}_f{fraction:g}'])
            for key, value in errors.items():
                maximum[key]=max(value, maximum.get(key,0.))
            rows.append(row)
    results=dict(rows=rows, fast_pulse_checks=[fast_limit(initial,frequency,f) for f in (.5,.9)],
                 max_primary_discrepancies=maximum)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(results,sort_keys=True,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
