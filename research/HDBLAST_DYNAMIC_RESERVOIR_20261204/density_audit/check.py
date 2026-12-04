"""Independent log-radius receiver, including the density variation of the axial action."""

import argparse
import json
from math import cos, exp, log, pi, sin, sqrt
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / "HDBLAST_EMITTER_INTERFERENCE_20261203/runs"
START_DENSITY = 1.45e-9
WIDTH = log(1.25)
ENERGY = 0.0006
BARRIER = 0.0003


class WallQuantities(NamedTuple):
    radius: float
    expansion: float
    velocity: float
    radiation: float
    magnetic: float
    electric: float
    gate: float
    gate_gradient: float
    radial_field: float
    flux: float
    normal_pressure: float
    energy_excess: float
    enthalpy: float
    clock_pressure: float
    potential_slope: float


def solve(s, plateau, transfer, phase, port=2., axial=2e5, omit_pressure=False, just_gate=False):
    a0, dust0, kphi0 = s["a"], s["chi_energy"], s["pi"]**2/2
    k = 2*s["sheet"]/(s["X"]**2+s["B"]**2)
    amp = 12*plateau/(1-2*BARRIER)
    field = sqrt(amp*BARRIER)/4
    on = log(dust0/START_DENSITY)/3
    end_ramp = on + WIDTH/3
    early_energy = dust0+kphi0+s["sheet"]
    bg2 = plateau*(2+plateau)
    mass0 = s["mu"]/a0**4
    off0 = mass0 + early_energy*(2+2*plateau+early_energy)
    osc = transfer @ [cos(phase), sin(phase)]
    # Scaled physical quantities are unity-normalized at the matching radius.
    start = [0.,0.,0.,0.,s["B"],k*s["X"],off0,mass0,*osc,0.,0.,0.]

    def values(n, y):
        _, x, mom, rr, gy, gd, gravity, mass, _, osc_p = y[:10]
        r = exp(-n)
        a, v, rad, B, X = a0/r, mom*r**3, rr*r**4, gy*r*r, gd*r*r/k
        h = sqrt(bg2 + gravity - 1/a**2)
        z = min(max(3*(n-on)/WIDTH, 0.), 1.)
        # Integral of the normalized beta(3,3) kernel and its first derivative.
        g = z**3*(10-15*z+6*z*z)
        gn = 90/WIDTH*z*z*(1-z)**2
        inc = -port*g*sqrt(ENERGY/(2*a0**3))*r*osc_p
        Z = 2*inc-X
        flux, normal = X*Z, (X*X+Z*Z-B*B)/2
        du = amp*x*x*(x*x/4-(1+BARRIER)*x/3+BARRIER/2)
        dVdq = amp/field*x*(x-1)*(x-BARRIER)
        old_k, dust = kphi0*r**6, dust0*r**3
        sheet = k*(X*X+B*B)/2
        excess = du + v*v/2 + rad + sheet + old_k + dust
        enthalpy = v*v + 4*(rad+sheet)/3 + 2*old_k + dust
        clock_pressure = (2*axial/3)*field*x*gn*B*X
        return WallQuantities(a,h,v,rad,B,X,g,gn,Z,flux,normal,excess,enthalpy,clock_pressure,dVdq)

    def rhs(n, y):
        a,h,v,rad,B,X,g,gn,Z,flux,normal,excess,enthalpy,pc,slope = values(n,y)
        _,x,_,_,_,_,_,mass,Q,P = y[:10]
        ep = 1+plateau+excess
        # H^2 + 1/a^2 - V0(2+V0) obeys Raychaudhuri with no Friedmann substitution.
        gravity_deriv = -6*ep*(enthalpy+(0. if omit_pressure else pc))-4*mass*exp(-4*n)-4*normal
        mass_deriv = -4*exp(4*n)*(normal+ep*flux/h)
        axial_force = 2*axial*g*B*X
        recip = 2*axial*B*(g*v+field*x*gn*h)
        return [1/h, v/(field*h),
                exp(3*n)*(axial_force-slope-4*v)/h, exp(4*n)*4*v*v/h,
                2*exp(2*n)*X/(a*h), exp(2*n)*(2*Z-2*k*B/a-recip)/h,
                gravity_deriv, mass_deriv,
                4*exp(n)*P/h,
                (-4*exp(-n)*Q+port*g*exp(n)*sqrt(a0**3/(2*ENERGY))*X)/h,
                3*pc, 3*abs(pc), 6*ep*pc]

    def saddle(n, y):
        return y[1]-BARRIER
    def majority(n, y):
        z = values(n,y)
        return z.radiation-(plateau+z.energy_excess)/2
    def time_limit(n, y):
        return y[0]-12.
    def mass_zero(n, y):
        return y[7]
    saddle.direction = majority.direction = time_limit.direction = 1
    mass_zero.direction = -1
    majority.terminal = time_limit.terminal = mass_zero.terminal = True

    sol = solve_ivp(rhs, (0., end_ramp if just_gate else 8.), start,
                    method="LSODA", rtol=3e-11,
                    atol=[2e-13,1e-14,2e-16,1e-17,1e-18,1e-19,2e-18,
                          1e-20,2e-13,2e-13,1e-24,1e-24,1e-24],
                    dense_output=True, events=(saddle, majority, time_limit, mass_zero),
                    max_step=0.003)
    if not sol.success:
        raise ArithmeticError(sol.message)
    if not just_gate and not any(len(ev) for ev in sol.t_events[1:]):
        raise ArithmeticError("Log-radius run exceeded its audit interval")

    def event(index):
        if not len(sol.t_events[index]):
            return None
        n = sol.t_events[index][0]
        return {"time":float(sol.sol(n)[0]),"radius":float(a0*exp(n))}
    # Subtract the exact baseline before forming the propagated Friedmann residual.
    gate_nodes = np.linspace(0.,min(end_ramp,sol.t[-1]),321)
    residual, normalized_pressure, curvature_samples = [], [], []
    maximum_curvature_difference = 0.
    for n, y in zip(gate_nodes,sol.sol(gate_nodes).T):
        a,h,v,rad,B,X,g,gn,Z,flux,normal,excess,enthalpy,pc,dVdq = values(n,y)
        residual.append(y[6] - excess*(2+2*plateau+excess) - y[7]*exp(-4*n))
        dust = dust0*exp(-3*n)
        normalized_pressure.append(abs(pc)/dust)
        if n >= on:
            # Local cold single-fluid realization, in a patch with uniform applied fields.
            # A fixed canonical displacement includes the dependence of X on the clock.
            z = min(max(3*(n-on)/WIDTH, 0.),1.)
            gnn = 540/WIDTH**2*z*(1-z)*(1-2*z)
            denominator = dust+pc
            if denominator <= 0:
                raise ArithmeticError("Clock enthalpy vanished within curvature diagnostic")
            prefactor = 2*axial*field*y[1]
            fixed_fields = -prefactor*X*B*(gnn/9+gn/3)/denominator
            fixed_displacement = fixed_fields + (prefactor*gn/3)**2 * B**2/(k*denominator)
            # Verify both partial derivatives at fixed external variables using displaced densities.
            # Skip endpoints where a symmetric difference would sample outside the switching layer.
            step = 1.e-4
            if .01 < z < .99:
                differences = []
                for relative_density in (1+step,1-step):
                    shifted = z-log(relative_density)/WIDTH
                    g_shift = shifted**3*(10-15*shifted+6*shifted**2)
                    differences.append(prefactor*(g_shift-g))
                test_fixed = -sum(differences)*X*B/(step**2*denominator)
                test_canonical = test_fixed + B**2*sum(dh*dh for dh in differences)/(2*k*step**2*denominator)
                maximum_curvature_difference = max(maximum_curvature_difference,
                                                   abs(test_fixed-fixed_fields),
                                                   abs(test_canonical-fixed_displacement))
            curvature_samples.append((y[0],fixed_fields,fixed_displacement,denominator/dust))
    curvature = np.array(curvature_samples)
    def extrema(column):
        return {which:{"value":float(curvature[idx,column]),"time":float(curvature[idx,0])}
                for which,idx in (("minimum",np.argmin(curvature[:,column])),
                                  ("maximum",np.argmax(curvature[:,column])))}

    last = sol.sol(gate_nodes[-1])
    return {
        "first_saddle":event(0),"first_radiation_majority":event(1),"mass_zero":event(3),
        "terminal_time":float(sol.y[0,-1]), "terminal_radius":a0*exp(sol.t[-1]),
        "max_gate_constraint_residual":float(np.max(np.abs(residual))),
        "gate_end_constraint_residual":float(residual[-1]),
        "max_gate_pressure_over_dust":max(normalized_pressure),
        "fixed_physical_field_curvature":extrema(1),"fixed_displacement_curvature":extrema(2),
        "minimum_clock_enthalpy_over_dust":float(min(curvature[:,3])),
        "maximum_local_curvature_finite_difference_error":float(maximum_curvature_difference),
        "clock_work_absolute":float(last[11]),"clock_work_signed":float(last[10]),
        "predicted_residual_if_pressure_omitted":float(last[12]),
    }


def compare(audit, primary):
    errors = {}
    for event in ("first_saddle","first_radiation_majority"):
        a,b = audit[event],primary[event]
        if (a is None) != (b is None):
            raise ArithmeticError(f"Event classification differs at {event}")
        if a:
            errors[event] = {k:abs(a[k]/b[k]-1) for k in ("radius","time")}
    if audit["first_radiation_majority"] is None:
        if (audit["mass_zero"] is None) != (primary["mass_zero"] is None):
            raise ArithmeticError("Mass boundary differs before radiation majority")
        errors["terminal"] = {
            k:abs(audit["terminal_"+k]/primary["end_"+k]-1) for k in ("radius","time")
        }
    if any(v>1e-6 for pair in errors.values() for v in pair.values()):
        raise ArithmeticError(f"Independent runs disagree at matched event: {errors}")
    return errors


def compare_phases(state, plateau, transfer, reference, removal_controls=False):
    cases = [(f"phase_{j}",j*pi/4,2.,2e5,reference["phase_grid"][str(j)]) for j in range(8)]
    if removal_controls:
        cases += [("axial_off",0.,2.,0.,reference["controls"]["axial_off"]),
                  ("port_off",0.,0.,2e5,reference["controls"]["port_off"])]
    result = {}
    for name,phase,port,axial,primary in cases:
        trace = solve(state,plateau,transfer,phase,port,axial)
        trace["comparison_relative_errors"] = compare(trace,primary)
        result[name] = trace
    return result


def run(carry, density, allocated):
    plateau = json.loads((PARENT/"plateau.json").read_bytes())["plateau_potential"]
    archive = json.loads((PARENT/"holdout.json").read_bytes())["rows"]
    rows = {r["label"]:r["final"] for r in archive if r["status"]=="upper_radius_limit"}
    results, fixed_budget = {}, {}
    for label in ("oct_mesh_center","oct_mesh_half_positive"):
        transfer = np.asarray(carry["rows"][label]["transfer"])
        nominal = compare_phases(rows[label],plateau,transfer,density["rows"][label],
                                 removal_controls=(label=="oct_mesh_center"))
        results.update({label+"_"+k:trace for k,trace in nominal.items()})

        allocation, primary = allocated["rows"][label], density["fixed_budget"][label]
        status, closed = allocation["status"], allocation["gate_stayed_closed"]
        if status != primary["parent_status"] or closed != primary["gate_stayed_closed"]:
            raise ArithmeticError("Fixed-budget native matching status disagrees")
        fixed = {"parent_status":status,"gate_stayed_closed":closed}
        if status == "upper_radius_limit" and closed:
            fixed["cases"] = compare_phases(allocation["final"],plateau,
                                            np.asarray(allocation["transfer"]),primary)
        fixed_budget[label] = fixed

    label = "oct_mesh_center"
    transfer = np.asarray(carry["rows"][label]["transfer"])
    broken = solve(rows[label],plateau,transfer,0.,omit_pressure=True,just_gate=True)
    correct = results[label+"_phase_0"]
    if (abs(broken["gate_end_constraint_residual"] - broken["predicted_residual_if_pressure_omitted"])
        > abs(broken["predicted_residual_if_pressure_omitted"])*0.001
        or abs(broken["gate_end_constraint_residual"]) < 100*correct["max_gate_constraint_residual"]):
        raise ArithmeticError("Pressure-subtraction control did not resolve constraint defect")
    return {"cases":results,"fixed_budget":fixed_budget,"pressure_omission_control":broken}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--carry",type=Path,default=HERE.parent/"supply/carried.json")
    parser.add_argument("--allocated",type=Path,default=HERE.parent/"supply/allocated.json")
    parser.add_argument("--density",type=Path,default=HERE.parent/"density/results.json")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    out=run(json.loads(args.carry.read_bytes()),json.loads(args.density.read_bytes()),
            json.loads(args.allocated.read_bytes()))
    args.output.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
