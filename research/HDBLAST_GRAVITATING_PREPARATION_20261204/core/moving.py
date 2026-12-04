"""Homogeneous gravitating charging apparatus on a closed shell, through its first current zero.

Run python -I moving.py --input <rectifier-results.json> --output <moving-results.json>.
The input is the fixed-radius rectifier record from the launch study. All energies
of individual modes are per copy. The total wall density includes kappa copies.
"""

import argparse
from dataclasses import dataclass
import json
from math import atan2, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G1 = 66.53692346204019
G2 = 116.64192840712242
OPERATORS = ("smooth_even", "smooth_even_lower_coupling", "odd_linear")


@dataclass(frozen=True)
class Geometry:
    label: str
    copies: int
    mass: float | None
    branch: str
    radius: float
    hubble: float


def geometries(launch_energy):
    yield Geometry("static", 1, None, "fixed_radius", 2., 0.)
    for copies in (1, 2):
        store = copies*launch_energy
        for mass in (4., 0.):
            a = 2.
            e = store/a**3
            h2 = e*(2.+e)+mass/a**4-1./a**2
            if h2<=0.:
                raise ArithmeticError("The registered launch roots must be distinct")
            for sign, branch in ((1., "expanding"), (-1., "contracting")):
                yield Geometry(f"k{copies}_mu{mass:.0f}_{branch}", copies, mass,
                               branch, a, sign*sqrt(h2))
        # At fixed energy H=mu=0 selects one positive radius.
        a = brentq(lambda z:z**4-2.*store*z**3-store**2,2.*store,2.*store+2.,xtol=1e-14)
        yield Geometry(f"k{copies}_mu0_turning",copies,0.,"turning",a,0.)


class Receiver:
    def __init__(self, parent, geometry, operator):
        self.geometry = geometry
        self.operator = operator
        self.omega = parent["omega_high1"]
        self.r = parent["omega_slow"]/self.omega
        if parent["omega_high2"] != 4*self.omega:
            raise ValueError("Source frequencies differ from the registered preparation")
        self.energy = parent["initial_energy_per_copy"]
        self.epsilon = parent["epsilon_over_displacement_unit"]
        self.eta = parent["results"][operator]["center"]["coupling_over_Omega_omega"]
        if not 0.<self.eta<1. or self.epsilon<=0.:
            raise ValueError("Unstable or nonsmooth preparation parameters")
        self.k = self.eta*self.r

    def terms(self,z,on):
        x,u,y,px,pu,py = z[:6]
        if self.operator=="odd_linear":
            f,df=x,1.
        else:
            length=hypot(x,self.epsilon)
            f,df=x*x/(length+self.epsilon),x/length
        k=self.k if on else 0.
        quad=x*x+16.*u*u+(self.r*y)**2
        kinetic=px*px+pu*pu+py*py
        interaction=-2.*k*y*f
        energy=self.energy*(kinetic+quad+interaction)
        # virial = (X.dV/dX)/2 in energy units normalized by U0.
        virial=quad-k*y*(f+x*df)
        virial_minus_kinetic=self.energy*(virial-kinetic)
        return energy,virial_minus_kinetic,interaction*self.energy,k*y*df,k*f

    def fluid(self,z,on):
        energy,stress,interaction,fx,fy=self.terms(z,on)
        volume=z[6]**3
        e=self.geometry.copies*energy/volume
        p=self.geometry.copies*stress/(3.*volume)
        return energy,e,p,stress,interaction,fx,fy

    def rhs(self,s,z,on):
        x,u,y,px,pu,py,a,H = z[:8]
        energy,e,p,stress,interaction,fx,fy = self.fluid(z,on)
        h=H/self.omega
        mu=self.geometry.mass
        accel=0. if mu is None else -3.*(1.+e)*(e+p)-2.*mu/a**4+1./a**2
        # s=Omega*tau, P_i/sqrt(2U0) is canonical momentum, not dX/ds.
        U=self.energy
        geom1=U*h*(px*px-x*x)
        geom2=U*h*(pu*pu-16.*u*u)
        geom_s=U*h*(py*py-(self.r*y)**2)
        geom_int=U*h*(y*fy+x*fx)
        return (px-.5*h*x, pu-.5*h*u, py-.5*h*y,
                -x+fx+.5*h*px, -16.*u+.5*h*pu, -(self.r**2)*y+fy+.5*h*py,
                a*h,accel/self.omega,
                geom1,geom2,geom_s,geom_int, 2.*U*px*fx,2.*U*py*fy,
                -h*stress)

    def snapshot(self,s,z,on):
        energy,e,p,stress,interaction,*_ = self.fluid(z,on)
        x,u,y,px,pu,py,a,H=z[:8]
        i1=self.energy*(x*x+px*px)
        i2=self.energy*(16.*u*u+pu*pu)
        slow=self.energy*((self.r*y)**2+py*py)
        mu=self.geometry.mass
        return dict(t=s/self.omega,a=a,H=H,mu=mu,wall_density=e,wall_pressure=p,
                    wall_enthalpy=e+p,oscillator_energy=energy,high1_energy=i1,high2_energy=i2,
                    slow_energy=slow,high_bare_energy=i1+i2,slow_over_benchmark=slow/.0006,interaction_energy=interaction,
                    scaled_positions=[x,u,y],scaled_momenta=[px,pu,py],
                    slow_phase=atan2(py,self.r*y),quadratures=[[x,px],[4.*u,pu],[self.r*y,py]],
                    scaled_donor_current=G1*px+G2*pu,
                    bulk_metric_f=None if mu is None else 1.+a*a-mu/(a*a),
                    friedmann_residual=None if mu is None else H*H+1./a**2-e*(e+2.)-mu/a**4,
                    geometric_work_by_mode=list(z[8:12]),interaction_work_to_high1=z[12],
                    interaction_work_to_slow=z[13],full_pressure_work=z[14])


def propagate(model, z0, s0, limit, on, tight):
    def event(s,z):
        return z[0] if on else G1*z[3]+G2*z[4]
    event.direction=0
    event.terminal=6 if on else 1
    sol=solve_ivp(lambda s,z:model.rhs(s,z,on), (s0,limit),z0,events=event,
                  rtol=2e-12 if tight else 3e-10, atol=1e-14 if tight else 2e-12,
                  max_step=.045 if tight else .12,method="DOP853",dense_output=True)
    if not sol.success or len(sol.t_events[0])!=(6 if on else 1):
        raise ArithmeticError("Missing registered source event")
    return sol


def run(model, theta, tight=False):
    z0=np.zeros(15)
    z0[:3]=(cos(theta),sin(theta)/4.,0.)
    z0[6:8]=(model.geometry.radius,model.geometry.hubble)
    charge=propagate(model,z0,0.,7.*pi,True,tight)
    at=charge.t_events[0][-1]
    transferred=charge.y_events[0][-1]
    coast=propagate(model,transferred,at,at+2.*pi,False,tight)
    stop=coast.t_events[0][0]
    end=coast.y_events[0][0]
    initial=model.snapshot(0.,z0,True)
    before=model.snapshot(at,transferred,True)
    after=model.snapshot(at,transferred,False)
    final=model.snapshot(stop,end,False)
    errors={"total_work":0.,"mode_work":0.,"interaction_work":0.,"total_volume_work":0.,
            "friedmann":0.}
    limits={"minimum_wall_enthalpy":float("inf"),"minimum_dominant_energy_margin":float("inf"),
            "minimum_oscillator_energy":float("inf")}
    if model.geometry.mass is not None:limits["minimum_bulk_metric_f"]=float("inf")
    target=model.energy
    for sol,on in ((charge,True),(coast,False)):
        # Fixed sampling allows independent replay at a different adaptive resolution.
        points=np.linspace(sol.t[0],sol.t[-1],257)
        states=sol.sol(points).T
        for s,z in zip(points,states):
            row=model.snapshot(s,z,on)
            e,p=row["wall_density"],row["wall_pressure"]
            limits["minimum_wall_enthalpy"]=min(limits["minimum_wall_enthalpy"],e+p)
            limits["minimum_dominant_energy_margin"]=min(limits["minimum_dominant_energy_margin"],e-abs(p))
            limits["minimum_oscillator_energy"]=min(limits["minimum_oscillator_energy"],row["oscillator_energy"])
            E=row["oscillator_energy"];GI=z[11]; WX=z[12]; WY=z[13]
            res=[abs(row["high1_energy"]-initial["high1_energy"]-z[8]-WX),
                 abs(row["high2_energy"]-initial["high2_energy"]-z[9]),
                 abs(row["slow_energy"]-z[10]-WY)]
            errors["total_work"]=max(errors["total_work"],abs(E-target-np.sum(z[8:12])))
            errors["mode_work"]=max(errors["mode_work"],*res)
            errors["interaction_work"]=max(errors["interaction_work"],abs(row["interaction_energy"]-GI+WX+WY))
            errors["total_volume_work"]=max(errors["total_volume_work"],abs(E-target-z[14]))
            if model.geometry.mass is not None:
                errors["friedmann"]=max(errors["friedmann"],abs(row["friedmann_residual"]))
                limits["minimum_bulk_metric_f"]=min(limits["minimum_bulk_metric_f"],row["bulk_metric_f"])
    gap=abs(after["oscillator_energy"]-before["oscillator_energy"])
    errors["node_switch_energy"]=gap
    # After six alternating donor zeros its positive velocity starts the first
    # free-coast current at J>0; the event goes from positive to negative.
    if after["scaled_donor_current"]<=0 or abs(final["scaled_donor_current"])>2e-12:
        raise ArithmeticError("Zero-current handoff failed")
    errors["opening_current"]=abs(final["scaled_donor_current"])
    final["scaled_current_slope_per_donor_phase"]=(-G1*end[0]-16.*G2*end[1]+
            .5*end[7]/model.omega*final["scaled_donor_current"])
    if final["scaled_current_slope_per_donor_phase"]>=0:
        raise ArithmeticError("The system did not reach the first downward current zero")
    if (max(errors.values())>5e-8 or min(limits.values())<=0 or
            (model.geometry.mass is not None and initial["wall_density"]<=0)):
        raise ArithmeticError(f"Failed local model diagnostics: {errors}, {limits}")
    return dict(geometry=model.geometry.label,branch=model.geometry.branch,kappa=model.geometry.copies,
                mu=model.geometry.mass,operator=model.operator,initial=initial,switch_before=before,
                switch_after=after,open=final,node_times=(charge.t_events[0]/model.omega).tolist(),
                checks=errors,sampled_limits=limits)


def calculate(parent):
    rows={}
    for geom in geometries(parent["initial_energy_per_copy"]):
        for prep,theta in parent["preparation_angles"].items():
            for op in OPERATORS:
                model=Receiver(parent,geom,op)
                row=run(model,theta)
                row["prep"]=prep
                fine=run(model,theta,True)
                err={key:abs(row["open"][key]-fine["open"][key]) for key in ("t","a","H","slow_energy","slow_phase")}
                if max(err.values())>5e-8:
                    raise ArithmeticError(f"Mesh/step sensitivity in {geom.label}: {err}")
                if geom.mass is None:
                    ref=parent["results"][op][prep]
                    if (abs(row["switch_before"]["slow_energy"]-ref["sixth_zero"]["slow_energy"])>1e-9 or
                            abs(row["switch_before"]["t"]-ref["sixth_zero_proper_time"])>1e-10):
                        raise ArithmeticError("Fixed-radius registered control changed")
                fine["prep"]=prep
                fine["refinement_at_open"]=err
                rows[f"{geom.label}__{prep}__{op}"]=fine
    compatibility={}
    for count in (1,2):
        u0=parent["initial_energy_per_copy"]
        e=count*u0/8.
        compatibility[str(count)]=dict(
            required_mu_for_a2_H0=4.-16.*e*(2.+e),
            minimum_abs_H_at_a2_nonnegative_mu=sqrt(e*(2.+e)-.25),
            maximum_per_copy_energy_at_a2_H0_nonnegative_mu=8.*(sqrt(1.25)-1.)/count,
            radius_for_full_charge_mu0_H0=next(g.radius for g in geometries(u0)
                    if g.copies==count and g.branch=="turning"))
    counts={op:sum(bool(row["open"]["slow_energy"]>.0006) for row in rows.values()
                   if row["geometry"]!="static" and row["operator"]==op) for op in OPERATORS}
    if counts!={"smooth_even":20,"smooth_even_lower_coupling":0,"odd_linear":0}:
        raise ArithmeticError("Moving finite-grid comparison classifications changed")
    return dict(launch_compatibility=compatibility,
                position_unit="sqrt(2 U0)/Omega_high1 for all three oscillators",
                phase_clock="Shell proper time, with dimensionless independent variable s=Omega_high1*t",
                moving_openings_above_comparison=counts,omega_high1=parent["omega_high1"],omega_high2=parent["omega_high2"],
                omega_slow=parent["omega_slow"],initial_energy_per_copy=parent["initial_energy_per_copy"],
                charge_comparison=.0006,energy_quadrature_unit="sqrt(2*initial_energy_per_copy)",
                cases=rows)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True,help="fixed-radius rectifier-results.json")
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    result=calculate(json.loads(args.input.read_text()))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
