"""Canonical matter and junction Hamiltonian check of a gravitating mode preparation."""
import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


U0 = .9781151496823585
OMEGA = 1511.7043847258083
R = 4. / OMEGA
EPSILON = .05
ANGLES = {"center": .01452122900046797, "half_positive": .09640482586421788}
PORTS = (66.53692346204019, 116.64192840712242)


@dataclass(frozen=True)
class Model:
    mu: float
    copies: int
    a0: float
    H0: float
    amplitude: float = U0


def initial(geometry, preparation):
    angle = ANGLES[preparation]
    a = geometry.a0
    f = 1 + a*a - geometry.mu/a**2
    gravitational_momentum = -a*a*math.asinh(a*geometry.H0/math.sqrt(f))
    q = (math.cos(angle), math.sin(angle)/4, 0.) if geometry.amplitude else (0., 0., 0.)
    return [a, gravitational_momentum, *q, 0.,0.,0.,0.]


def fields(s, geometry, eta, kind):
    a, pa, q1,q2,qs, pi1,pi2,pis = s[:8]
    root = math.sqrt(a/geometry.a0)
    x1,x2,y = q1/root,q2/root,qs/root
    u1,u2,v = pi1*root,pi2*root,pis*root
    if kind == 'smooth':
        mag = math.hypot(x1,EPSILON)
        shape = x1*x1/(mag+EPSILON)
        der = x1/mag
    else:
        shape,der = x1,1.
    k = eta*R
    # Half the gradient of V/U0 in intrinsic displacement coordinates.
    h1,h2,hs = x1-k*y*der,16*x2,R*R*y-k*shape
    kinetic = u1*u1+u2*u2+v*v
    potential = x1*x1+16*x2*x2+(R*y)**2-2*k*shape*y
    energy = geometry.amplitude*(kinetic+potential)
    pressure = geometry.copies*geometry.amplitude*(x1*h1+x2*h2+y*hs-kinetic)/(3*a**3)
    f = 1+a*a-geometry.mu/a**2
    if f<=0:
        raise ArithmeticError('Canonical exterior chart reached f<=0')
    sqrtf = math.sqrt(f)
    boost = pa/(a*a)
    adot = -sqrtf*math.sinh(boost)
    return (x1,x2,y,u1,u2,v,h1,h2,hs,energy,pressure,sqrtf,boost,adot)


def rhs(t,s,geometry,eta,kind):
    a = s[0]
    x1,x2,y,u1,u2,v,h1,h2,hs,U,p,sqrtf,boost,adot = fields(s,geometry,eta,kind)
    fprime = 2*a+2*geometry.mu/a**3
    # C=κU+a³−a² sqrt(f) cosh(Pa/a²) with κ copies of the matter symplectic form.
    padot = (3*a*a*(p-1)+(2*a*sqrtf+a*a*fprime/(2*sqrtf))*math.cosh(boost)
             -2*a*sqrtf*boost*math.sinh(boost))
    root = math.sqrt(a/geometry.a0)
    return (adot/OMEGA,padot/OMEGA,root*u1,root*u2,root*v,
            -h1/root,-h2/root,-hs/root,-3*a*a*adot*p/OMEGA)


def physical(s,g,eta,kind):
    a = s[0]
    x1,x2,y,u1,u2,v,h1,h2,hs,U,p,sqrtf,boost,adot = fields(s,g,eta,kind)
    return dict(a=float(a), H=adot/a, slow_energy=g.amplitude*((R*y)**2+v*v),
                slow_phase=math.atan2(v,R*y), per_copy_energy=U,
                high1_quadratures=[x1,u1],high2_quadratures=[4*x2,u2],slow_quadratures=[R*y,v],
                current=PORTS[0]*u1+PORTS[1]*u2, pressure=p)


def diagnostics(solution, stop, geometry, eta, kind):
    states=solution.sol(np.linspace(solution.t[0],stop,97))
    hj, work, finite_pressure = [],[],[]
    for s in states.T:
        x1,x2,y,u1,u2,v,h1,h2,hs,U,p,sqrtf,boost,adot=fields(s,geometry,eta,kind)
        a=s[0]
        hj.append(abs(1+geometry.copies*U/a**3-math.sqrt(sqrtf**2+adot**2)/a))
        work.append(abs(geometry.copies*(U-geometry.amplitude)-s[-1]))
        # Independent numerical virtual-work check: displace only a at fixed q's and pi's.
        h = a*2e-5
        e = []
        for shift in [-2,-1,1,2]:
            state = s.copy()
            state[0] += h*shift
            e.append(fields(state,geometry,eta,kind)[9])
        derivative=(e[0]-8*e[1]+8*e[2]-e[3])/(12*h)
        finite_pressure.append(abs(p+geometry.copies*derivative/(3*a*a)))
    return dict(junction=max(hj), total_work=max(work), finite_difference_pressure=max(finite_pressure))


def run(geometry,prep,eta,kind):
    def donor_zero(t,s,*params): return s[2]
    def port_zero(t,s,*params): return PORTS[0]*s[5]+PORTS[1]*s[6]
    first=solve_ivp(rhs,(0,6*math.pi),initial(geometry,prep),args=(geometry,eta,kind),
                    events=donor_zero,rtol=3e-12,atol=4e-15,
                    method="LSODA",max_step=.037,dense_output=True)
    if not first.success or len(first.t_events[0])!=6:
        raise ArithmeticError("Expected six donor nodes on the integration interval")
    latch=first.t_events[0][-1]
    at_latch=first.sol(latch)
    coast=solve_ivp(rhs,(latch,latch+2),at_latch,args=(geometry,0.,kind),
                    events=port_zero,rtol=3e-12,atol=4e-15,
                    method="LSODA",max_step=.026,dense_output=True)
    if not coast.success or not len(coast.t_events[0]):
        raise ArithmeticError("Missing first coasted zero of the native current")
    stop=coast.t_events[0][0]
    final=coast.sol(stop)
    on=physical(at_latch,geometry,eta,kind)
    off=physical(at_latch,geometry,0.,kind)
    end=physical(final,geometry,0.,kind)
    checks=diagnostics(first,latch,geometry,eta,kind)
    coast_checks = diagnostics(coast,stop,geometry,0.,kind)
    checks = {name:max(value,coast_checks[name]) for name,value in checks.items()}
    checks["node_switch_work"]=abs(on["per_copy_energy"]-off["per_copy_energy"])
    checks["current_at_opening"]=abs(end["current"])
    if checks["total_work"]>1e-7 or max(checks[k] for k in checks if k!="total_work")>2e-8:
        raise ArithmeticError(f"Conservation, pressure or opening check failed: {checks}")
    return dict(initial=physical(first.sol(0.),geometry,eta,kind),
                node_times=(first.t_events[0]/OMEGA).tolist(),latch_time=latch/OMEGA,
                coast_duration=(stop-latch)/OMEGA,opening_time=stop/OMEGA,latch=on,opening=end,checks=checks)


def local_model(mu,copies,branch,amplitude=U0):
    if branch=="turn":
        a0=brentq(lambda a:a**4-2*copies*amplitude*a**3-(copies*amplitude)**2,1,8)
        h=0.
    else:
        a0=2.
        rho=copies*amplitude/a0**3
        h=math.sqrt(rho*(2+rho)+mu/a0**4-1/a0**2)
        h=h if branch=="expanding" else -h
    return Model(mu,copies,a0,h,amplitude)


def vacuum_control():
    g=Model(4.,1,2.,0.,0.)
    duration=.03
    s=solve_ivp(rhs,(0.,duration*OMEGA),initial(g,"center"),args=(g,0.,"smooth"),
                method="DOP853",atol=2e-15,rtol=1e-13,max_step=.5,dense_output=True)
    if not s.success: raise ArithmeticError(s.message)
    t=np.linspace(0,duration,81)
    states=s.sol(t*OMEGA)
    a=np.sqrt(4-t*t)
    expansion=np.array([fields(y,g,0.,"smooth")[-1]/y[0] for y in states.T])
    err=max(np.max(abs(states[0]-a)),np.max(abs(expansion+t/a**2)))
    if err>1e-12 or np.any(states[2:8]!=0):
        raise ArithmeticError("Tension-only exact solution or empty-matter invariance failed")
    return {"mu4_tension_only_duration":duration,"mu4_terminal_a":float(states[0,-1]),
            "mu4_exact_max_error":float(err),"max_matter_amplitude":float(np.max(abs(states[2:8]))),
            "mu0_tension_only_H_squared_at_2":-.25}


def calculations():
    rows={}
    for copies in (1,2):
        models=[(mu,branch) for mu in (0,4) for branch in ("expanding","contracting")]
        models.append((0,"turning"))
        for mu,branch in models:
            geometry=local_model(mu,copies,"turn" if branch=="turning" else branch)
            for prep in ANGLES:
                for label,eta,kind in (("smooth_even",.96,"smooth"),
                                       ("smooth_even_lower_coupling",.90,"smooth"),
                                       ("odd_linear",.96,"linear")):
                    name=f"k{copies}_mu{mu}_{branch}__{prep}__{label}"
                    rows[name]=run(geometry,prep,eta,kind)
    return rows


def compare(primary, rows):
    moving={name for name in primary["cases"] if not name.startswith("static__")}
    if set(rows)!=moving:
        raise ArithmeticError(f"Missing or unmatched moving geometries: {set(rows)^moving}")
    maxima = {}
    for key,case in rows.items():
        reference=primary["cases"][key]
        deltas = {"event_times":max(abs(case["latch_time"]-reference["switch_before"]["t"]),
                                    abs(case["opening_time"]-reference["open"]["t"]))}
        if len(reference["node_times"])!=6:
            raise ArithmeticError(f"Missing primary nodes for {key}")
        deltas["node_times"]=max(abs(np.asarray(case["node_times"])-reference["node_times"]))
        for check,snapshot in (("initial","initial"),("latch","switch_before"),("opening","open")):
            s,other=case[check],reference[snapshot]
            differences={field:abs(s[field]-other[name]) for field,name in
                         (("a","a"),("H","H"),("pressure","wall_pressure"),
                          ("per_copy_energy","oscillator_energy"),("slow_energy","slow_energy"))}
            differences["phase"]=abs(math.remainder(s["slow_phase"]-other["slow_phase"],2*math.pi)) if check!="initial" else 0.
            quads=[s["high1_quadratures"],s["high2_quadratures"],s["slow_quadratures"]]
            differences["quadratures"]=float(np.max(abs(np.asarray(quads)-other["quadratures"])))
            if (s["slow_energy"]>=.0006)!=(other["slow_energy"]>=.0006):
                raise ArithmeticError(f"Energy threshold disagrees at {check} for {key}")
            for name,error in differences.items():
                deltas[name]=max(deltas.get(name,0.),error)
        for name,error in deltas.items():
            maxima[name]=max(maxima.get(name,0.),error)
        # Direct comparisons use absolute differences in the registered nondimensional units.
        if max(deltas.values())>1.e-7 or deltas["slow_energy"]>3.e-10:
            raise ArithmeticError(f"Independent canonical solution disagrees for {key}: {deltas}")
    return maxima


def check(primary):
    rows=calculations()
    comparison=compare(primary,rows)
    maxima={key:max(row["checks"][key] for row in rows.values())
            for key in next(iter(rows.values()))["checks"]}
    return {"cases":rows,"max_checks":maxima,"max_primary_differences":comparison,
            "tension_only_control":vacuum_control()}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--primary",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    doc=check(json.loads(args.primary.read_bytes()))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(doc,sort_keys=True,indent=2,allow_nan=False)+"\n")
