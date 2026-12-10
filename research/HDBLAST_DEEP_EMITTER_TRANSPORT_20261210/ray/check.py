"""Reproduce the vacuum-gap null map, dust constraints, conservative fluence limits and controls."""
import argparse
import json
from math import exp, pi, sqrt
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from transport import RayMap, root


def simpson(f,end,n=256):
    if n%2: raise ValueError('Need an even panel count')
    h=end/n
    return h*(f(0.)+f(end)+sum((4 if i%2 else 2)*f(i*h) for i in range(1,n)))/3


def radial_reference(m):
    """Independent quadratures in sqrt(R0−R), from the first integral of the angular junction."""
    def values(y):
        R=m.radius-y*y
        r02,r2=m.radius*m.radius,R*R
        D=(R+m.radius)*(1+m.mu/(2*r02*r2)+m.energy**2*(r02+r2)/(r02*r2)**2)
        return R,-y*sqrt(D),2/sqrt(D)
    y_end=sqrt(m.radius-m.h)
    def source_clock(y): return values(y)[2]
    def src_advanced(y):
        r,v,ds=values(y)
        return ds/(m.source_beta(r)-v)
    def src_retarded(y):
        r,v,ds=values(y)
        return ds/(m.source_beta(r)+v)
    def rec_retarded(t):
        a=sqrt(4-t*t)
        return a/(a*a-t)
    def rec_advanced(t):
        a=sqrt(4-t*t)
        return a/(a*a+t)
    source_horizon=simpson(source_clock,y_end)
    Vs=m.tortoise(m.radius)+simpson(src_advanced,y_end)
    Vr=m.tortoise(2.)+simpson(rec_advanced,m.horizon_tau)
    gh=m.h/m.source_beta(m.h)*exp(-m.k*(Vr-Vs))
    def ray(sigma):
        y=root(lambda y:simpson(source_clock,y,64)-sigma,0.,y_end)
        r,v,_=values(y)
        us=-m.tortoise(m.radius)+simpson(src_retarded,y)
        t=root(lambda t: -m.tortoise(2.)+simpson(rec_retarded,t)-us,0.,m.horizon_tau*.97)
        a=sqrt(4-t*t)
        return t,(m.source_beta(r)+v)/(a-t/a)
    return dict(horizon_sigma=source_horizon,horizon_g=gh,V_source_h=Vs,V_receiver_h=Vr),ray


def record(m,s):
    t,g=m.ray(s)
    R,v,Vs,_=m.source_state(s)
    a,adot,Vr,_=m.receiver_state(t)
    return dict(sigma=s,tau=t,source_radius=R,receiver_radius=a,g=g,
                receiving_H=adot/a,source_radial_speed=v,
                total_luminosity_ratio=g*g,local_flux_ratio=g*g*(R/a)**3)


def calculate(parents):
    constraint=json.loads((parents/'HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/results.json').read_text())['separate_emitter']
    omega=json.loads((parents/'HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json').read_text())['omega_high1']
    def construct(n): return RayMap(constraint['maximum_untrapped_radius_full_energy'],constraint['energy_per_tube'],n=n)
    m=construct(1600)
    coarse=construct(400)
    horizon,reference=radial_reference(m)
    Ts=2*pi/omega
    sample_s=(0.,2*Ts,4*Ts,8*Ts,16*Ts,24*Ts)
    samples=[record(m,s) for s in sample_s]
    control=record(m,m.horizon_sigma)
    ref_error_t,ref_error_g,refinement=0.,0.,0.
    for s,row in zip(sample_s,samples):
        t,g=reference(s)
        tc,gc=coarse.ray(s)
        ref_error_t=max(ref_error_t,abs(t-row['tau']))
        ref_error_g=max(ref_error_g,abs(g-row['g']))
        refinement=max(refinement,abs(tc-row['tau']),abs(gc-row['g']))
    # Compare infalling dust pressure/velocity and the signed angular junction along the exterior.
    max_kinetic_residual=0.
    max_signed_residual=0.
    for i in range(201):
        R,v,_,beta=m.source_state(m.horizon_sigma*i/200)
        max_kinetic_residual=max(max_kinetic_residual,abs(beta**2-v*v-m.f(R)))
        max_signed_residual=max(max_signed_residual,abs(sqrt(v*v+1+R*R)-beta-2*m.energy/R**2))
    # The bound on exterior advance is independent of ray tracing. R''<=-accel_bound throughout.
    threshold=m.radius-m.h
    accel_bound=m.h+(m.mu-2*m.energy*m.source_beta(m.radius))/m.radius**3
    advance_bound=m.tortoise(m.radius)+sqrt(2*threshold/accel_bound)/m.source_beta(m.h)
    if not horizon['V_source_h']<=advance_bound<m.tortoise(2.):
        raise ArithmeticError('Cannot certify chronological ordering of the two exterior histories')
    # A pointlike, passive emitter at the previous radius on the same initial slice is a null control.
    old=constraint['radius']
    Wo,dWo=m.label(old,0.,m.tortoise(old),sqrt(m.f(old)))
    to=m.arrival(Wo)
    ao,_,_,_=m.receiver_state(to)
    go=m.label(*m.receiver_state(to))[1]/dWo
    # Weak flat-in-proper-time source over eight high-mode periods: normalize emitted energy to one.
    # Confirm the time transformation by integrating received g^2 against the receiving proper time.
    t1=m.ray(8*Ts)[0]
    t0,g0=m.ray(0.)
    direct=simpson(lambda s:m.ray(s)[1],8*Ts,128)/(8*Ts)
    def receiver_integrand(delta):
        if delta==0: return g0*g0
        if delta>=t1-t0-1e-15: return m.ray(8*Ts)[1]**2
        target=m.label(*m.receiver_state(delta+t0))[0]
        s=root(lambda s:m.label(*m.source_state(s))[0]-target,0.,8*Ts)
        return m.ray(s)[1]**2
    mapped=simpson(receiver_integrand,t1-t0,128)/(8*Ts)
    if not (control['g'] < samples[-1]['g'] < direct < g0 < m.h**3/(2*m.energy)):
        raise ArithmeticError('Exterior frequency and fluence ordering failed')
    if max(abs(direct-mapped),max_kinetic_residual,max_signed_residual,refinement,
           ref_error_t, ref_error_g,abs(horizon['horizon_g']-control['g']),
           abs(m.horizon_sigma-horizon['horizon_sigma']))>2e-8:
        raise ArithmeticError('Null map did not match conservation, refinement or static-time quadrature')
    return dict(source_energy=m.energy,source_radius=m.radius,horizon_radius=m.h,omega=omega,
                earliest=samples[0],samples=samples,horizon=control,
                fast_periods_before_source_horizon=m.horizon_sigma/Ts,
                shallow_null_control=dict(source_radius=old,tau=to,receiver_radius=ao,g=go,
                                          delay_ratio=t0/to),
                cutoff_check=dict(source_horizon_advanced=horizon['V_source_h'],
                                  analytical_source_advanced_upper=advance_bound,
                                  receiver_initial_advanced=m.tortoise(2.),
                                  receiver_horizon_advanced=horizon['V_receiver_h']),
                eight_period_flat_luminosity=dict(source_duration=8*Ts,receiver_duration=t1-t0,
                    total_energy_fraction=direct,receiving_clock_integral=mapped),
                checks=dict(radial_reference_max_tau_difference=ref_error_t,
                            radial_reference_max_g_difference=ref_error_g,
                            radial_reference_horizon_g_difference=abs(horizon['horizon_g']-control['g']),
                            radial_reference_horizon_sigma_difference=abs(m.horizon_sigma-horizon['horizon_sigma']),
                            fine_coarse_max_difference=refinement,
                            max_dust_velocity_constraint=max_kinetic_residual,
                            max_dust_signed_junction=max_signed_residual))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--research',type=Path,required=True)
    ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args()
    result=calculate(args.research)
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
