"""Independent expansion-clock replay of an actual launch record, in shell proper-time units."""

import argparse
import json
import math
from pathlib import Path
from typing import NamedTuple

import numpy as np
from scipy.integrate import solve_ivp


class Fields(NamedTuple):
    a: float
    H: float
    velocity: float
    radiation: float
    B: float
    X: float
    gate: float
    gate_gradient: float
    incoming: float
    flux: float
    normal_pressure: float
    energy_excess: float
    density: float
    enthalpy: float


def solve(endpoint, quadratures, energy, port=2., coupling=2e5):
    a0, dust0 = endpoint["a"], endpoint["chi_energy"]
    threshold, width, plateau, b = 1.45e-9, math.log(1.25), .111, .0003
    if endpoint["active"] != 1 or dust0 <= threshold or energy <= 0:
        raise ValueError("Late model requires a massive population, an unopened gate and positive source energy")
    on = math.log(dust0/threshold)/3
    k = 2*endpoint["sheet"] / (endpoint["X"]**2 + endpoint["B"]**2)
    spectator = endpoint["pi"]**2/2
    amp = 12*plateau/(1-2*b)
    F = math.sqrt(amp*b)/4
    mass0 = endpoint["mu"]/a0**4
    excess0 = dust0+spectator+endpoint["sheet"]
    G0 = mass0 + excess0*(2+2*plateau+excess0)
    source0 = 2*energy*sum(x*x for x in quadratures)

    # N=log(a/a0); scale v by exp(3N), R by exp(4N), B,D by exp(2N).
    # G=H²+1/a²−V0(2+V0) evolves by Raychaudhuri; M=mu/a0⁴ evolves by its flux law.
    start = [0.,0.,0.,0.,endpoint["B"],k*endpoint["X"],G0,mass0,*quadratures,
             0.,0.,0.,0.,0.,0.,endpoint["phi"]]

    def fields(n, state):
        t, x, momentum, heat, mag, displacement, G, M, Q, P = state[:10]
        inv = math.exp(-n)
        a, v, rad, B, X = a0/inv, momentum*inv**3, heat*inv**4, mag*inv**2, displacement*inv**2/k
        H = math.sqrt(plateau*(2+plateau)+G-1/a**2)
        z = min(1.,max(0.,3*(n-on)/width))
        gate = z**3*(10-15*z+6*z*z)
        gradient = 90/width*z*z*(1-z)**2
        I = -port*gate*math.sqrt(energy/(2*a0**3))*inv*P
        Z = 2*I-X
        flux = X*Z
        pn = (X*X+Z*Z-B*B)/2
        sheet = k*(X*X+B*B)/2
        dust, stiff = dust0*inv**3, spectator*inv**6
        du = amp*x*x*(x*x/4-(1+b)*x/3+b/2)
        excess = du+v*v/2+rad+sheet+dust+stiff
        rho = plateau+excess
        clock_pressure = 2*coupling*F*x*gradient*B*X/3
        enthalpy = v*v+4*(rad+sheet)/3+dust+2*stiff+clock_pressure
        return Fields(a,H,v,rad,B,X,gate,gradient,I,flux,pn,excess,rho,enthalpy)

    def rhs(n, state):
        a,H,v,rad,B,X,g,gn,I,flux,pn,excess,rho,enthalpy = fields(n,state)
        t,x,momentum,heat,mag,displacement,G,M,Q,P = state[:10]
        slope = amp/F*x*(x-1)*(x-b)
        axial = 2*coupling*B
        off = -6*(1+rho)*enthalpy-4*M*math.exp(-4*n)-4*pn
        mass = -4*math.exp(4*n)*(pn+(1+rho)*flux/H)
        impx = 2*(2*I-X)-2*k*B/a-axial*(g*v+F*x*gn*H)
        source_x, source_u = math.exp(-n/2)*Q, math.exp(n/2)*P
        return [1/H,v/(F*H),math.exp(3*n)*(axial*g*X-slope-4*v)/H,
                math.exp(4*n)*4*v*v/H,2*math.exp(2*n)*X/(a*H),math.exp(2*n)*impx/H,
                off,mass,4*math.exp(n)*P/H,
                (-4*math.exp(-n)*Q+port*g*math.exp(n)*math.sqrt(a0**3/(2*energy))*X)/H,
                2*flux/H,3*enthalpy,2*a**3*I**2/H,2*a**3*X**2/H,2*a**3*flux/H,
                2*energy*(source_u**2-source_x**2),endpoint["pi"]*math.exp(-3*n)/H]

    def saddle(n,y):
        return y[1]-b

    def majority(n,y):
        f = fields(n,y)
        return f.radiation-f.density/2

    def deadline(n,y):
        return y[0]-12.

    def mass_zero(n,y):
        return y[7]

    saddle.direction, mass_zero.direction, deadline.direction = 1,-1,1
    mass_zero.terminal = deadline.terminal = True
    sol = solve_ivp(rhs,(0.,8.),start,method="LSODA",rtol=3e-11,
                    atol=[2e-13,1e-14,2e-16,1e-17,1e-18,1e-19,2e-18,1e-20,2e-13,2e-13,
                          1e-17,1e-16,1e-13,1e-13,1e-13,1e-13,1e-14],
                    events=(saddle,majority,deadline,mass_zero),dense_output=True,max_step=.003)
    if not sol.success or not any(len(ev) for ev in sol.t_events[2:]):
        raise ArithmeticError("Independent late integration failed or remained unfinished")

    def marker(n):
        y=sol.sol(n)
        f=fields(n,y)
        return {"time":float(y[0]),"radius":f.a,"H":f.H,"radiation_fraction":f.radiation/f.density}

    def first(index):
        events=sol.t_events[index]
        return marker(events[0]) if len(events) else None

    intervals = []
    for lo, hi in zip(sol.t_events[1][::2], np.r_[sol.t_events[1][1::2],sol.t[-1]]):
        intervals.append((lo,hi))
    longest = max((hi-lo for lo,hi in intervals),default=0.)
    one = next((marker(lo+1) for lo,hi in intervals if hi-lo>=1),None)
    wall_error, source_error, constraint_error = 0.,0.,0.
    phi = sol.y[16]
    if phi.min()<=.06 or phi.max()>=.36:
        raise ArithmeticError("Original scalar left its force-free interval")
    for n,s in zip(sol.t,sol.y.T):
        a,H,v,rad,B,X,g,gn,I,flux,pn,excess,rho,enthalpy = fields(n,s)
        C = s[6]-excess*(2+2*plateau+excess)-s[7]*math.exp(-4*n)
        constraint_error = max(constraint_error,abs(C))
        wall_error = max(wall_error,abs(excess-excess0-s[10]+s[11]))
        source = 2*energy*(math.exp(-n)*s[8]**2+math.exp(n)*s[9]**2)
        scale = source0+source+sum(abs(v) for v in s[13:16])
        source_error = max(source_error,abs(source-source0+s[13]+s[14]-s[15])/scale)
    if constraint_error>4e-8 or wall_error>4e-8 or source_error>4e-8:
        raise ArithmeticError(("Independent budgets failed",constraint_error,wall_error,source_error))
    budget = None
    if len(sol.t_events[1]):
        n = sol.t_events[1][0]
        state = sol.sol(n)
        f = fields(n,state)
        radiation_energy = f.a**3*f.radiation

        # Integrate the kinetic and radiation ledgers on every dense-output segment.
        edges = np.r_[sol.t[sol.t<n],n]
        half = np.diff(edges)/2
        nodes,weights = np.polynomial.legendre.leggauss(6)
        points = ((edges[:-1,None]+edges[1:,None])/2 + half[:,None]*nodes).ravel()
        t,x,momentum,heat,mag,disp,G = sol.sol(points)[:7]
        a = a0*np.exp(points)
        H = np.sqrt(plateau*(2+plateau)+G-1/a**2)
        v,rad = momentum*np.exp(-3*points),heat*np.exp(-4*points)
        B,X = mag*np.exp(-2*points),disp*np.exp(-2*points)/k
        z = np.clip(3*(points-on)/width,0,1)
        gate = z**3*(10-15*z+6*z*z)
        slope = amp/F*x*(x-1)*(x-b)

        def integral(values):
            return float(half @ (values.reshape(-1,len(nodes)) @ weights))/radiation_energy

        potential_work = integral(-a**3*slope*v/H)
        axial_work = integral(2*coupling*a**3*gate*B*X*v/H)
        heat_work = integral(4*a**3*v*v/H)
        kinetic_pressure_work = integral(1.5*a**3*v*v)
        radiation_pressure_work = integral(a**3*rad)
        kinetic = f.a**3*f.velocity**2/(2*radiation_energy)
        kinetic_ledger = potential_work+axial_work-heat_work-kinetic_pressure_work-kinetic
        radiation_ledger = heat_work-radiation_pressure_work-1
        if max(abs(kinetic_ledger),abs(radiation_ledger))>2e-7:
            raise ArithmeticError("The release-field kinetic or radiation budget failed")
        budget = {"radiation_comoving_energy":float(radiation_energy),
                  "gross_incoming_over_radiation":float(state[12]/radiation_energy),
                  "net_incoming_over_radiation":float(state[14]/radiation_energy),
                  "source_expansion_work_over_radiation":float(state[15]/radiation_energy),
                  "potential_work_on_field_over_radiation":potential_work,
                  "axial_work_on_field_over_radiation":axial_work,
                  "damping_heat_over_radiation":heat_work,
                  "kinetic_pressure_work_over_radiation":kinetic_pressure_work,
                  "radiation_pressure_work_over_radiation":radiation_pressure_work,
                  "field_kinetic_over_radiation":kinetic,
                  "relative_kinetic_ledger_residual":kinetic_ledger,
                  "relative_radiation_ledger_residual":radiation_ledger}

    longest_interval = None
    if intervals:
        lo,hi = max(intervals,key=lambda bounds:bounds[1]-bounds[0])
        longest_interval = {"start":marker(lo),"end":marker(hi)}
    certificate = None
    if port and coupling and len(sol.t_events[2]) and not len(sol.t_events[0]):
        n = sol.t[-1]
        s = sol.y[:,-1]
        f = fields(n,s)
        x = s[1]
        # At/below the saddle each summand is positive. Subtracting the
        # plateau from the full potential would lose this tiny excess.
        delta = b-x
        potential_excess = amp*x*x*(b*(2-b)/12+(2-b)*delta/6+delta*delta/4)
        sheet = k*(f.X*f.X+f.B*f.B)/2
        source = 2*energy*(math.exp(-n)*s[8]**2+math.exp(n)*s[9]**2)/f.a**3
        available = potential_excess+f.velocity**2/2+f.radiation+sheet+source
        barrier = plateau*b**3*(2-b)/(1-2*b)
        H_floor = math.sqrt(plateau*(2+plateau)-1/f.a**2)
        drift = abs(endpoint["pi"])*math.exp(-3*n)/(3*H_floor)
        if (delta>=0 and f.gate==1 and f.gate_gradient==0 and s[7]>=0 and
            s[16]-drift>.06 and s[16]+drift<.36 and min(potential_excess,source,sheet,f.radiation)>=0
            and available<barrier):
            certificate = {"available_density":float(available),"barrier_density":barrier,
                           "available_over_barrier":float(available/barrier),"gate":f.gate,
                           "original_scalar":float(s[16]),"remaining_scalar_drift_bound":float(drift)}
    return {"first_saddle":first(0),"first_majority":first(1),"one_efold":one,
            "maximum_radiation_majority_efolds":float(longest),"mass_zero":first(3),
            "longest_majority_interval":longest_interval,
            "terminal":marker(sol.t[-1]),"max_constraint_error":float(constraint_error),
            "max_wall_energy_error":float(wall_error),"max_source_relative_error":float(source_error),
            "first_majority_energy_budget":budget,"post_interval_no_crossing":certificate}


def compare_events(independent, primary):
    differences = {}
    for key, other in (("first_saddle","first_saddle"), ("first_majority","first_radiation_majority"),
                       ("mass_zero","mass_zero")):
        result, reference = independent[key],primary[other]
        if (result is None) != (reference is None):
            raise ArithmeticError(f"First event disagrees with proper-time solver for {key}")
        if result is not None:
            differences[key] = max(abs(result[q]/reference[q]-1) for q in ("time","radius"))
    differences["terminal"] = max(abs(independent["terminal"][q]/primary["end_"+q]-1)
                                  for q in ("time","radius"))
    span = independent["maximum_radiation_majority_efolds"]
    if (span>=1) != (primary["majority_efolds"]>=1):
        raise ArithmeticError("Solvers disagree on one full e-fold of radiation majority")
    differences["majority_span_absolute"] = abs(span-primary["majority_efolds"])
    if max(differences.values()) > 1e-6:
        raise ArithmeticError(f"Expansion-clock and proper-time solutions disagree: {differences}")
    return differences


def calculate(row):
    status, closed, endpoint = row["status"],row["gate_stayed_closed"],row["final"]
    if status != "upper_radius_limit" or not closed:
        return {"native_status":status,"late_start":False,"gate_stayed_closed":closed,
                "last_radius":endpoint["a"],"minimum_armed_dust_density":row["min_armed_dust"],
                "pre_average_maximum_phi":row["pre_average_max_phi"],"native_guard":row["native_guard"]}
    prepared = row["prepared"]
    energy, phase = prepared["slow_energy"], prepared["slow_phase"]
    quadratures = np.asarray(row["transfer"]) @ [math.cos(phase),math.sin(phase)]
    matched_energy = float(energy*np.dot(quadratures,quadratures))
    if not math.isclose(matched_energy,row["slow_energy_at_endpoint"],rel_tol=2e-12):
        raise ArithmeticError("Reconstructed slow energy disagrees with native endpoint")
    cases = {}
    for label,port,coupling in (("primary",2.,2e5),("port_off",0.,2e5),("axial_off",2.,0.)):
        case = solve(endpoint,quadratures,energy,port,coupling)
        case["comparison_errors"] = compare_events(case,row["receiver"][label])
        cases[label]=case
    return {"native_status":status,"late_start":True,"gate_stayed_closed":closed,
            "matched_energy_per_copy":matched_energy,
            "matched_phase_radians":math.atan2(quadratures[1],quadratures[0]),"cases":cases}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    records=parser.add_mutually_exclusive_group(required=True)
    records.add_argument("--joint",type=Path,help="Combined native output containing rows")
    records.add_argument("--handoffs",type=Path,nargs="+",help="Individual completed native records")
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    rows=(json.loads(args.joint.read_bytes())["rows"] if args.joint else
          {path.stem:json.loads(path.read_bytes()) for path in args.handoffs})
    out={name:calculate(row) for name,row in sorted(rows.items())}
    args.output.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
