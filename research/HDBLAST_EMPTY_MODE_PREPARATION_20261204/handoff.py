"""Transport three decoupled source modes to the first zero of the total emitter current.

Read a rectifier result and the original #216 holdout. The closed, co-located
preparation uses a fixed radius, the same units of proper time for all modes,
and the undepleted U0 as its quadrature energy unit. Native source q,p are
reconstructed from the emitting-tube radius. The native shell and source
clocks differ by its lapse once the collar evolution begins.
"""

import argparse
import json
from math import atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path

from scipy.optimize import brentq

G1=66.53692346204019
G2=116.64192840712242


def rotate(pair, theta):
    x,v=pair
    return [x*cos(theta)+v*sin(theta),v*cos(theta)-x*sin(theta)]


def norm2(pair):
    return sum(x*x for x in pair)


def coast(record, previous, omega, slow_omega, u0):
    when=record["sixth_zero"]
    a=[when["high1_displacement_quadrature"],when["high1_momentum_quadrature"]]
    b=record["high2_quadratures_at_switch"]
    slow=[when["slow_displacement_quadrature"],when["slow_momentum_quadrature"]]
    if a[1]<=0 or abs(a[0])>1e-12:
        raise ValueError("Sixth high-mode node has incompatible direction or displacement")
    Eslow=norm2(slow)*u0
    Efast=(norm2(a)+norm2(b))*u0
    if abs(Efast+Eslow-u0)>1e-10:
        raise ArithmeticError("Initial post-node energy discrepancy")
    def state(phase):
        return rotate(a,phase),rotate(b,4*phase),rotate(slow,slow_omega*phase/omega)
    def current(phase):
        c1,c2,_=state(phase)
        return G1*c1[1]+G2*c2[1]
    # Prior to 1.35 the dominant high-mode term has a strictly positive lower
    # bound. The derivative is strictly negative throughout the root bracket.
    left,right=1.35,1.8
    current_floor=G1*(a[1]*cos(left)-abs(a[0]))-G2*hypot(*b)
    decrease_floor=G1*(a[1]*min(sin(left),sin(right))-abs(a[0]))-4*G2*hypot(*b)
    if min(current_floor,decrease_floor,current(left),-current(right))<=0:
        raise ArithmeticError("Analytic first-zero bracket failed")
    phase=brentq(current,left,right,xtol=5e-15)
    ca,cb,cs=state(phase)
    radius=previous["source_r0"]
    # #216 has incoming(tube)=-sum_j g_j p_j/(2r).
    def native(pair,frequency):
        return [sqrt(2*radius*u0)*pair[0]/frequency,sqrt(2*u0/radius)*pair[1]]
    q1,p1=native(ca,omega); q2,p2=native(cb,4*omega)
    amp_norm=sqrt(2*u0/radius)/(2*radius)
    emitted=-(G1*p1+G2*p2)/(2*radius)
    slope=(G1*omega**2*q1+G2*(4*omega)**2*q2)/(2*radius**2)
    ctheta=[previous["c1"],previous["c2"]]
    original_slope=amp_norm*omega*(G1*ctheta[0]+4*G2*ctheta[1])
    # The magnitude of (J,J') is at least A-4B: the primary donor has circular
    # quadratures of length A; the 4*Omega donor circulates on an ellipse whose
    # maximum radius is 4B. Thus every phase with J=0 has nonzero J' here.
    any_phase_floor=G1*hypot(*a)-4*G2*hypot(*b)
    lower_abs_slope=omega*amp_norm*any_phase_floor
    high_phase_energies=[norm2(ca)*u0,norm2(cb)*u0]
    actual_fast=.5*(radius*(p1*p1+p2*p2)+(omega*omega*q1*q1+16*omega*omega*q2*q2)/radius)
    if (any_phase_floor<=0 or abs(slope)<lower_abs_slope or abs(emitted)>2e-13 or
        abs(actual_fast-Efast)>1e-12 or abs(norm2(cs)*u0-Eslow)>1e-13):
        raise ArithmeticError("Boundary value, slope or energy check failed")
    side=sqrt(Eslow/u0)
    slow_unit=[cs[0]/side,cs[1]/side]
    control_phase=record["wait_to_positive_slow_turn_after_disconnect"]*omega
    return dict(coast_proper_time=phase/omega,proper_clock_since_preparation=record["sixth_zero_proper_time"]+phase/omega,
                first_zero_phase=phase,first_zero_bracket=[left,right],
                prep_to_first_bracket_current_floor=current_floor,minus_current_derivative_floor_in_bracket=decrease_floor,
                high1_quadratures=ca,high2_quadratures=cb,high_quadratures_in_own_joint_energy_units=[v/sqrt(Efast/u0) for v in ca+cb],
                native_source_radius=radius,native_q1=q1,native_p1=p1,native_q2=q2,native_p2=p2,
                high1_energy=high_phase_energies[0],high2_energy=high_phase_energies[1],high_energy_total=actual_fast,
                slow_energy=Eslow,slow_quadratures=cs,slow_unit_quadratures=slow_unit,slow_phase=atan2(cs[1],cs[0]),
                total_source_energy=actual_fast+Eslow,initial_native_incoming=emitted,
                incoming_at_immediate_node_opening=-amp_norm*current(0.),
                incoming_when_slow_first_at_positive_rest=-amp_norm*current(control_phase),
                incoming_slope_wrt_source_proper_time=slope,parent_incoming_slope_wrt_source_proper_time=original_slope,
                any_current_zero_absolute_slope_floor=lower_abs_slope,ratio_to_parent_initial_slope=slope/original_slope)


def calculate(result,holdout):
    u0=result["initial_energy_per_copy"]
    out={}
    for prep,r in result["results"]["smooth_even"].items():
        row=next(x for x in holdout["rows"] if x["label"]=="oct_mesh_"+prep)
        out[prep]=coast(r,row,result["omega_high1"],result["omega_slow"],u0)
    return dict(high_native_couplings=[G1,G2],retained_energy_unit=u0,continuations=out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rectifier",type=Path,required=True)
    p.add_argument("--holdout",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    data=calculate(json.loads(args.rectifier.read_text()),json.loads(args.holdout.read_text()))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+"\n")
