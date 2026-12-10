"""Compare canonical quadratic scalar loading and free evolution with two fluid endpoints."""
import argparse
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


def read(path):
    return json.loads(path.read_text())


def phase_control(a0, h0, mu, s0, r0, omega, phase, max_phase_step):
    # Solve using dimensionless phase time x=omega*(tau-tau_end).
    # q=omega*phi and u=dphi/dtau have the same normalization.
    q0 = sqrt(2*s0)*cos(phase)
    u0 = sqrt(2*s0)*sin(phase)
    def rhs(x, y):
        a, h, q, u, virial = y
        r = r0*(a0/a)**4
        s = (q*q+u*u)/2
        return [a*h/omega,
                (1/a**2-2*mu/a**4-(1+r+s)*(3*u*u+4*r))/omega,
                u, -q-3*h*u/omega,
                u*u-q*q-3*h*q*u/omega]
    def equal_pressure(x, y):
        return y[3]**2-y[2]**2
    equal_pressure.direction = 1
    sol = solve_ivp(rhs, (0, 8*pi), [a0, h0, q0, u0, 0.],
                    events=equal_pressure, method='DOP853', rtol=2e-12,
                    atol=2e-14, max_step=max_phase_step)
    if not sol.success:
        raise ArithmeticError(sol.message)
    a,h,q,u,virial = sol.y
    r = r0*(a0/a)**4
    e = (q*q+u*u)/2+r
    constraint = np.max(abs(h*h+1/a**2-e*(2+e)-mu/a**4))
    invariant = np.max(abs((q*u-q0*u0)-virial))
    if max(constraint,invariant)>2e-9 or np.max(h)>=0.:
        raise ArithmeticError("Short free-field trajectory failed its constraints")
    return dict(first_upward_pressure_zero=float(sol.t_events[0][0]/omega),
                final_H=float(h[-1]), final_a=float(a[-1]),
                largest_H=float(max(h)), constraint_residual=float(constraint),
                virial_residual=float(invariant))


def screen(front, tail, mu):
    a, h, s, r = (tail[name] for name in ('a', 'H', 'vacuum', 'radiation'))
    dt = tail['tau']-front
    e = s+r
    if min(a,s,r,mu,dt)<=0 or h>=0:
        raise ValueError("Require a contracting positive-mass tail with two components")
    residual = abs(h*h+1/a**2-e*(2+e)-mu/a**4)
    if residual>1e-9:
        raise ValueError("Inconsistent tail geometry")
    omega = sqrt(s/e)/dt
    # Rationalized positive root of e*(2+e)<=1/(4*mu).
    e_star = 1/(4*mu*(sqrt(1+1/(4*mu))+1))
    h_star = 1/(2*sqrt(mu))
    deficit = 3*s+4*r-1/(8*mu)
    obstruction = max(3*e_star/abs(h), 4.5*e_star*h_star/deficit)
    offset = h+3*e_star/omega
    slope = -deficit+4.5*e_star*h_star/omega
    earliest = -8*mu*h
    pressure_zero = pi/(4*omega)
    if not (deficit>0 and omega>obstruction and max(offset,slope)<0 and pressure_zero<earliest):
        raise ArithmeticError("The all-phase coast exclusion does not follow for this input")
    controls = {}
    for label, phase in [('potential',0.),('mixed',pi/4),('kinetic',pi/2)]:
        coarse = phase_control(a,h,mu,s,r,omega,phase,pi/6)
        fine = phase_control(a,h,mu,s,r,omega,phase,pi/16)
        difference = max(abs(fine[key]-coarse[key])
                         for key in ('final_a','final_H','largest_H','first_upward_pressure_zero'))
        if difference>2e-7:
            raise ArithmeticError('First cycles did not converge')
        controls[label] = dict(fine, refinement_difference=difference)
    if controls['potential']['first_upward_pressure_zero']>pressure_zero*(1+1e-8):
        raise ArithmeticError("Potential-only start violates the phase bound")
    return dict(loading_span=dt,tail=dict(a=a,H=h,mu=mu,scalar=s,radiation=r),
                target_potential_fraction=s/e,required_omega=omega,
                sufficient_coast_omega_threshold=obstruction,
                hypothetical_bounce_density_ceiling=e_star,
                hypothetical_branch_abs_H_ceiling=h_star,
                averaged_density_margin=deficit,virial_offset=offset,
                virial_slope=slope,rest_pressure_zero_by=pressure_zero,
                earliest_turnaround_delay=earliest,four_period_controls=controls)


def evaluate(moving, calibrated):
    compact = moving['cases']['0.8']['tail']
    native = calibrated['cases']['center']['pulse']
    return dict(compact=screen(moving['first_light']['tau'],compact,compact['mass']),
                calibrated=screen(native['first_arrival'],native['end'],native['end']['mu']))


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--moving', type=Path, default=here.parent/'moving/results.json')
    parser.add_argument('--calibrated', type=Path, default=here.parent/'calibrated/results.json')
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = evaluate(read(args.moving),read(args.calibrated))
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
