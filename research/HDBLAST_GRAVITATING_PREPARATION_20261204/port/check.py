"""Evolve a homogeneous gravitating wall opening into two radial, absorbing bulk channels."""
import argparse
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


U0 = 0.9781151496823585
OMEGA = 1511.7043847258083
G1, G2 = 66.53692346204019, 116.64192840712242


def gate(s, width):
    z = min(1., max(0., s / (2*pi*width)))
    return z**3 * (10. + z * (-15. + 6.*z))


def stress(a, q1, q2, qs, v1, v2, vs, kappa):
    high = U0 * (q1*q1 + v1*v1 + q2*q2 + v2*v2)
    slow = U0 * (qs*qs + vs*vs)
    pressure_high = kappa*U0*(q1*q1 + q2*q2 - v1*v1 - v2*v2)/(3.*a**3)
    pressure_slow = kappa*U0*(qs*qs - vs*vs)/(3.*a**3)
    return high, slow, kappa*(high + slow)/a**3, pressure_high, pressure_slow


def run_port(state, kappa, *, cycles=8., width=1., enabled=True, rtol=5e-11):
    if cycles <= 0 or width <= 0 or kappa <= 0:
        raise ValueError('Positive duration, gate width and source multiplicity required')
    q, v = np.asarray(state['quadratures'], dtype=float).T
    initial = np.r_[state['a'], state['H'], state['mu'], q, v, np.zeros(5)]
    end = 2*pi*cycles

    def rhs(s, y):
        a, h, mass, q1, q2, qs, v1, v2, vs = y[:9]
        high, slow, e, p1, ps = stress(a, q1, q2, qs, v1, v2, vs, kappa)
        drive = gate(s, width)**2 if enabled else 0.
        j = G1*v1 + G2*v2
        flux = kappa*U0*drive*j*j/a**3
        grav = 1./a**2 - 3.*(1.+e)*(e+p1+ps) - 2.*mass/a**4
        return (a*h/OMEGA, (grav-flux)/OMEGA, 2.*a**4*(1.+e-h)*flux/OMEGA,
                v1-h*q1/(2.*OMEGA), 4.*v2-h*q2/(2.*OMEGA), (4.*vs-.5*h*qs)/OMEGA,
                -q1+(h*v1-G1*drive*j)/(2.*OMEGA), -4.*q2+(h*v2-G2*drive*j)/(2.*OMEGA),
                (-4.*qs+.5*h*vs)/OMEGA,
                a**3*flux/OMEGA, -3.*h*a**3*p1/OMEGA, -3.*h*a**3*ps/OMEGA,
                flux/OMEGA, grav/OMEGA)

    def metric_zero(s, y):
        return 1. + y[0]**2 - y[2]/y[0]**2

    sol = solve_ivp(rhs, (0., end), initial, method='DOP853', rtol=rtol,
                    atol=.004*rtol, max_step=.19, dense_output=True, events=metric_zero)
    if not sol.success:
        raise ArithmeticError(sol.message)
    # Include integration nodes as well as a mesh fixed before integration.
    sample = np.unique(np.r_[sol.t, np.linspace(0., end, int(np.ceil(cycles*80))+1)])
    a,h,mass,q1,q2,qs,v1,v2,vs,emit,work_h,work_s,recoil,gravity = sol.sol(sample)
    high,slow,e,ph,ps = stress(a,q1,q2,qs,v1,v2,vs,kappa)
    f = 1.+a*a-mass/a**2
    z = 1.+e-h
    norm = f+(a*h)**2
    constraint = h*h+1./a**2-e*(2.+e)-mass/a**4
    work_err = kappa*(high-high[0])+emit-work_h
    slow_err = kappa*(slow-slow[0])-work_s
    recoil_err = h-h[0]+recoil-gravity
    if min(norm) <= 0. or min(z) <= 0.:
        raise ArithmeticError('Positive-tension junction or outgoing-null orientation lost')
    unsquared = np.sqrt(norm)-a*(1.+e)
    errors = {k:float(max(abs(arr))) for k,arr in [('friedmann',constraint),('unsquared',unsquared),
              ('high_work',work_err),('slow_work',slow_err),('H_budget',recoil_err)]}
    if max(errors.values()) > max(2e-8, 300.*rtol):
        raise ArithmeticError(f'Failed energy or gravitational consistency: {errors}')
    return dict(cycles=cycles,width=width,enabled=enabled,initial_current=G1*v[0]+G2*v[1],
                initial_high_energy=high[0],initial_slow_energy=slow[0],
                final=dict(a=a[-1],H=h[-1],mu=mass[-1],wall_density=e[-1],wall_pressure=(ph+ps)[-1],
                           high_energy=high[-1],slow_energy=slow[-1],
                           quadratures=[[q1[-1],v1[-1]],[q2[-1],v2[-1]],[qs[-1],vs[-1]]]),
                emitted_comoving=emit[-1],high_geometric_work=work_h[-1],slow_geometric_work=work_s[-1],
                recoil=recoil[-1],smooth_H_change=gravity[-1],min_f=min(f),min_mu=min(mass),min_z=min(z),
                f_zero_proper_times=list(sol.t_events[0]/OMEGA),max_residuals=errors)


def impulse_limit():
    """Pressureless matter with a prescribed positive normalized pulse, independent of the oscillator law."""
    a0, e0, m0, loss = 2., .12, .5, .08
    h0 = sqrt(e0*(2.+e0)+m0/a0**4-1./a0**2)
    target_h = h0-loss
    target_mu = m0+2.*a0**4*(1.+e0-h0)*loss
    records = []
    for duration in (.02,.01,.005,.0025,.00125):
        def rhs(z,y):
            a,h,mu,e = y
            flux_dz = loss*30.*z*z*(1.-z)**2
            return (duration*a*h, duration*(1./a**2-3.*(1.+e)*e-2.*mu/a**4)-flux_dz,
                    2.*a**4*(1.+e-h)*flux_dz, -3.*duration*h*e-flux_dz)
        sol = solve_ivp(rhs,(0.,1.),[a0,h0,m0,e0],method='DOP853',rtol=1e-12,atol=1e-14,max_step=.02)
        if not sol.success: raise ArithmeticError(sol.message)
        a,h,mu,e=sol.y[:,-1]
        records.append(dict(duration=duration,a=a,H=h,mu=mu,e=e,H_error=abs(h-target_h),
                            mu_error=abs(mu-target_mu),constraint=h*h+1./a**2-e*(2.+e)-mu/a**4))
    for prev,cur in zip(records,records[1:]):
        if not all(.45 < cur[k]/prev[k] < .55 for k in ('H_error','mu_error')):
            raise ArithmeticError('Prescribed short-pulse limit did not converge at first order')
    return dict(a0=a0,e0=e0,mu0=m0,H0=h0,loss=loss,target_H=target_h,target_mu=target_mu,rows=records)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--moving',required=True,type=Path)
    parser.add_argument('--research',required=True,type=Path)
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    data=json.loads(args.moving.read_text())
    handoff=json.loads((args.research/'HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json').read_text())
    if (data['initial_energy_per_copy'],data['omega_high1'],data['omega_high2'],data['omega_slow']) != (U0,OMEGA,4.*OMEGA,4.) or list(handoff['high_native_couplings'])!=[G1,G2]:
        raise ValueError('Inherited energy, frequencies, or load differ from the replayed parent')
    primary, controls = {}, {}
    for name,row in data['cases'].items():
        if row['mu'] is None or row['operator']!='smooth_even': continue
        primary[name]=run_port(row['open'],row['kappa'])
        if row['geometry']=='k1_mu4_expanding' and row['prep']=='center':
            for label,opts in [('closed',dict(enabled=False)),('half_cycle',dict(width=.5)),('two_cycles',dict(width=2.)),('tight',dict(rtol=2e-12))]:
                controls[label]=run_port(row['open'],row['kappa'],**opts)
    if len(primary)!=20 or len(controls)!=4:
        raise AssertionError('Missing registered preparations or controls')
    if controls['closed']['emitted_comoving']!=0. or any(r['emitted_comoving']<=0. or r['final']['high_energy']>=1e-8*r['initial_high_energy'] for r in primary.values()):
        raise AssertionError('Port controls or donor depletion failed')
    result=dict(cases=primary,controls=controls,impulse_limit=impulse_limit())
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
