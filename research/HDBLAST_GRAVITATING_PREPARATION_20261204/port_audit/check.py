"""Independent one-way null emission driven by the three prepared shell oscillators."""
import argparse
import json
import math
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


U0 = .9781151496823585
OMEGA = 1511.7043847258083
FREQUENCIES = (1., 4., 4./OMEGA)
G1,G2 = 66.53692346204019,116.64192840712242


def integrate(a0,H0,mu0,kappa,quadratures,port=True,periods=8.):
    q0,p0=np.array(quadratures).T
    e0=kappa*U0*(q0@q0+p0@p0)/a0**3
    z0=1+e0-H0
    start=[a0,z0,*q0,*p0,0.,0.,0.,0.,0.]

    def data(s, y):
        a,z=y[:2]
        root=math.sqrt(a/a0)
        q1,q2,qs=[q/root for q in y[2:5]]
        p1,p2,ps=[p*root for p in y[5:8]]
        kinetic=U0*(p1*p1+p2*p2+ps*ps)
        potential=U0*(q1*q1+q2*q2+qs*qs)
        e,p=kappa*(kinetic+potential)/a**3,kappa*(potential-kinetic)/(3*a**3)
        zeta=min(1.,max(0.,s/(2*math.pi))) if port else 0.
        gate=zeta**3*(10+zeta*(-15+6*zeta))
        current=G1*p1+G2*p2
        F=kappa*U0*(gate*current)**2/a**3
        H=1+e-z
        mass_density=(z-1)*(z-1)+1/a**2-2*e*z
        return (a,z,H,e,p,mass_density,F,gate,current,kinetic+potential,
                [[q1,p1],[q2,p2],[qs,ps]])

    def rhs(s,y):
        a,z,H,e,p,u,F,gate,current,U,quads=data(s,y)
        ratio=a/a0
        # Radius-rescaled canonical positions and momenta.  Density cancels
        # from the two-oscillator dissipative matrix in these coordinates.
        j=G1*y[5]+G2*y[6]
        dqs=[omega*ratio*pi for omega,pi in zip(FREQUENCIES,y[5:8])]
        dps=[-omega*q/ratio-gate**2*g*j/(2*OMEGA)
             for omega,q,g in zip(FREQUENCIES,y[2:5],(G1,G2,0.))]
        # Neither H nor mu is an integration variable. In particular, the
        # luminosity F cancels identically from dz/dtau.
        dz=2+1/a**2+2*z*z-z*(4+e-3*p)
        smooth_acceleration=1/a**2-3*(1+e)*(e+p)-2*u
        return [a*H/OMEGA,dz/OMEGA,*dqs,*dps,2*a**4*z*F/OMEGA,F/OMEGA,
                a**3*F/OMEGA,3*a**3*H*p/OMEGA,smooth_acceleration/OMEGA]

    def metric_zero(s,y):
        a,_,_,_,_,u,*_=data(s,y)
        return 1+a*a-u*a*a

    sol=solve_ivp(rhs,(0.,periods*2*math.pi),start,method="LSODA",atol=3e-14,
                  rtol=2e-12,max_step=.051,dense_output=True,events=metric_zero)
    if not sol.success: raise ArithmeticError(sol.message)
    maxima={"mass":0.,"energy":0.,"H":0.}
    for s,y in zip(sol.t,sol.y.T):
        a,z,H,e,p,u,F,gate,current,U,quads=data(s,y)
        mu=a**4*u
        dmu,impulse,emitted,work,smooth=y[8:]
        maxima["mass"]=max(maxima["mass"],abs(mu-mu0-dmu))
        maxima["energy"]=max(maxima["energy"],abs(kappa*U-e0*a0**3+emitted+work))
        maxima["H"]=max(maxima["H"],abs(H-H0+impulse-smooth))
    # Sampled extrema need the same proper-time grid across integrators.
    # Marginal spheres use dense-output roots and do not depend on this grid.
    grid=np.linspace(0.,periods*2*math.pi,1+int(512*periods))
    minz,minf,maxF=z0,math.inf,0.
    for s,y in zip(grid,sol.sol(grid).T):
        a,z,H,e,p,u,F,*_=data(s,y)
        minz,minf,maxF=min(minz,z),min(minf,1+a*a-u*a*a),max(maxF,F)
    if max(maxima.values())>1e-7 or minz<=0:
        raise ArithmeticError(f"Invalid budgets or chart {maxima}, z={minz}, f={minf}")
    a,z,H,e,p,u,F,gate,current,U,qn=data(sol.t[-1],sol.y[:,-1])
    dmu,impulse,emitted,work,smooth=sol.y[8:,-1]
    if gate and (dmu<=0 or impulse<=0 or abs(H-H0-smooth+impulse)>1.e-7):
        raise ArithmeticError("Outgoing positive flux failed to add mass or decelerate the shell")
    zeros=[]
    for event in sol.t_events[0]:
        a_h,z_h,H_h,e_h,*_=data(event,sol.sol(event))
        zeros.append({"time":float(event/OMEGA),"radius":a_h,"H":H_h,
                      "inward_rate":-z_h,"outward_rate":H_h+1+e_h})
    return {"f_zeroes":zeros,"end_a":a,"end_Hdot":1/a**2-3*(1+e)*(e+p)-2*u-F,"end_H":H,"end_mu":a**4*u,"initial_mu":mu0,"energy_per_copy":U,
            "end_slow_energy":U0*(qn[2][0]**2+qn[2][1]**2),"end_quadratures":qn,
            "end_e":e,"end_p":p,"end_z":z,"min_z":minz,"min_f":minf,"max_F":maxF,
            "emitted_comoving":emitted,"mass_gain_from_flux":dmu,"recoil_impulse":impulse,
            "smooth_H_change":smooth,"pressure_work":work,"max_budget_errors":maxima}


def main_rows(opening,port=True):
    rows={}
    for name,case in opening["cases"].items():
        if not name.endswith("__smooth_even"): continue
        kname,muname,branch=name.split("__")[0].split("_")
        kappa,mu=int(kname[1:]),float(muname[2:])
        s=case["opening"]
        quads=[s[q] for q in ("high1_quadratures","high2_quadratures","slow_quadratures")]
        rows[name]=integrate(s["a"],s["H"],mu,kappa,quads,port)
    if len(rows)!=20: raise ArithmeticError("Expected two preparations on ten moving geometries")
    return rows


def impulse_check():
    # Put a discontinuity into e and H on each side at fixed a. z is preserved.
    err=0.
    for h in (-.51,0.,.51):
        a,e0,d=2.04,.13,.107
        z=1+e0-h
        def mu(e,H):
            return a**4*(H*H+1/a**2-e*(2+e))
        m0=mu(e0,h)
        m1=mu(e0-d,h-d)
        expected=2*a**4*z*d
        fixed_h=mu(e0-d,h)
        err=max(err,abs(m1-m0-expected),abs((m1-fixed_h)-a**4*d*(d-2*h)),
                abs((1+e0-d)-(h-d)-z))
    if err>1e-12:raise ArithmeticError("Fixed-radius outgoing-null limit failed")
    return float(err)


def inverse_check(inverse):
    # Rerun the prepared matter and the junction, starting with the original
    # freely chosen radius and expansion rate returned by each primary shot.
    audit=runpy.run_path(str(Path(__file__).resolve().parents[1]/"independent/check.py"))
    out={}
    for name,shot in inverse["runs"].items():
        cap,prep=name.split("_",1)
        kappa=int(cap[1:])
        geom=audit["Model"](shot["initial_mu"],kappa,shot["initial_radius"],shot["initial_H"])
        opened=audit["run"](geom,prep,.96,"smooth")["opening"]
        quads=[opened[q] for q in ("high1_quadratures","high2_quadratures","slow_quadratures")]
        end=integrate(opened["a"],opened["H"],geom.mu,kappa,quads)
        dif={name:abs(end[k]-shot[name]) for name,k in
             (("final_mu","end_mu"),("final_radius","end_a"),("final_H","end_H"),
              ("final_slow_energy","end_slow_energy"),("final_Hdot","end_Hdot"))}
        if (max(dif.values())>5e-8 or abs(end["end_a"]-2)>1.e-8 or abs(end["end_H"])>1.e-8 or
            end["end_Hdot"]>=0 or (geom.mu>=0)!=shot["physical_launch"]):
            raise ArithmeticError(f"Independent replay of tuned launch failed: {name} {dif}")
        out[name]={"physical_initial_mass":bool(geom.mu>=0),"initial_mu":geom.mu,
                   "final_a":end["end_a"],"final_H":end["end_H"],"final_mu":end["end_mu"],
                   "final_Hdot":end["end_Hdot"],"minimum_f":end["min_f"],
                   "max_endpoint_discrepancy":max(dif.values())}
    if len(out)!=4: raise ArithmeticError("Expected four primary local shots")
    return out


def compare(row,ref):
    final=ref["final"]
    errors={name:abs(row[k]-final[name]) for name,k in
            (("a","end_a"),("H","end_H"),("mu","end_mu"),("slow_energy","end_slow_energy"),
             ("wall_density","end_e"),("wall_pressure","end_p"))}
    errors["quadratures"]=float(np.max(abs(np.array(row["end_quadratures"])-final["quadratures"])))
    for name,k in (("emitted_comoving","emitted_comoving"),("recoil","recoil_impulse"),
                   ("smooth_H_change","smooth_H_change")):
        errors[name]=abs(row[k]-ref[name])
    horizons=[v["time"] for v in row["f_zeroes"]]
    if len(horizons)!=len(ref["f_zero_proper_times"]):
        raise ArithmeticError("Number of marginal-sphere occurrences disagrees")
    errors["horizon_times"]=max((abs(t-r) for t,r in zip(horizons,ref["f_zero_proper_times"])),default=0.)
    if max(errors.values())>1.e-7:
        raise ArithmeticError(f"Independent null-coordinate comparison failed: {errors}")
    return errors


def calculate(opening,primary,inverse):
    rows=main_rows(opening)
    maxima={}
    for name,row in rows.items():
        errors=compare(row,primary["cases"][name])
        for quantity,value in errors.items():
            maxima[quantity]=max(maxima.get(quantity,0.),value)
    # The matched source-port removal should leave zero flux and constant mass.
    name="k1_mu4_expanding__center__smooth_even"
    prev=opening["cases"][name]["opening"]
    q=[prev[k] for k in ("high1_quadratures","high2_quadratures","slow_quadratures")]
    closed=integrate(prev["a"],prev["H"],4.,1,q,port=False)
    if closed["recoil_impulse"]!=0. or closed["emitted_comoving"]!=0. or abs(closed["end_mu"]-4)>1e-8:
        raise ArithmeticError("Closed-port null flux or mass constancy failed")
    return {"cases":rows,"max_primary_differences":maxima,
            "closed_control":{"row":name,"result":closed,"differences":compare(closed,primary["controls"]["closed"])},
            "fixed_radius_impulse_max_error":impulse_check(),"inverse_endpoint_checks":inverse_check(inverse)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("opening","primary","inverse","output"):
        p.add_argument("--"+key,type=Path,required=True)
    args=p.parse_args()
    data=calculate(*(json.loads(path.read_bytes()) for path in (args.opening,args.primary,args.inverse)))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(data,sort_keys=True,indent=2,allow_nan=False)+"\n")
