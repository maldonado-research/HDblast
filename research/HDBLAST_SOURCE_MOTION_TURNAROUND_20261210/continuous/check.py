"""Follow the same vacuum-to-radiation interaction from the first arriving energy onward."""
import argparse
import json
from math import exp, log, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent.parent


def history(end, rate, age, *, fine=False):
    a0, h0, vac0, rad0, mass = [end[k] for k in ("a","H","vacuum","radiation","mu")]
    # Time and density units are the receiver tension and the AdS light-crossing time.
    def state(t, y):
        n, h, logr = y
        a = a0*np.exp(n)
        vac = vac0*np.exp(-rate*t)
        rad = np.exp(logr)
        return a,h,vac,rad

    def rhs(t, y):
        a,h,vac,rad = state(t,y)
        return [h, 1/a**2 - 4*(1+vac+rad)*rad - 2*mass/a**4, rate*vac/rad-4*h]

    def turn(t,y): return y[1]
    turn.direction=1
    def maximum(t,y): return y[1]
    maximum.direction=-1
    def equal(t,y): return y[2]-log(vac0)+rate*t
    equal.direction=1
    def inner_cut(t,y): return y[0]-log(.80)
    inner_cut.terminal=True
    inner_cut.direction=-1
    sol=solve_ivp(rhs,(0,age),[0.,h0,log(rad0)],method="DOP853",
                  rtol=2e-13 if fine else 3e-12,atol=2e-15 if fine else 2e-14,
                  max_step=age/(420 if fine else 220),events=(turn,maximum,equal,inner_cut),dense_output=True)
    if not sol.success: raise ArithmeticError(sol.message)
    def sample(t):
        a,h,vac,rad=state(t,sol.sol(t))
        e=vac+rad
        return dict(t=float(t),a=a,H=h,vacuum=vac,radiation=rad,rad_share=rad/e,
                    friedmann_ratio=h*h/(2*rad), curvature_ratio=1/(2*a*a*rad),
                    bulk_ratio=mass/(2*rad*a**4), quadratic_ratio=e*e/(2*rad))
    times=np.unique(np.r_[0.,np.geomspace(1e-4,sol.t[-1],180),
                         np.concatenate(sol.t_events)])
    trace=[sample(t) for t in times]
    events={key:[sample(t) for t in ev] for key,ev in
            zip(("bounce","maximum","radiation_equals_vacuum","inner_cut"),sol.t_events)}
    residual=max(abs(z["friedmann_ratio"]-(1+z["vacuum"]/z["radiation"]+
                        z["quadratic_ratio"]-z["curvature_ratio"]+z["bulk_ratio"])) for z in trace)
    if residual>1e-6: raise ArithmeticError(f"Scaled Friedmann residual {residual}")
    return dict(tail=end,rate=rate,events=events,trace=trace,end=trace[-1],constraint_error=residual)


def certificate(z, mass, rate):
    """A conservative future interval at a finite, expanding tail of the numerical solution."""
    a,h,V,r=[z[k] for k in ("a","H","vacuum","radiation")]
    e=V+r
    hcap=sqrt(e*(2+e)+mass/a**4)
    positive=V/r+z["quadratic_ratio"]+z["bulk_ratio"]
    growth=sqrt(.01/z["curvature_ratio"])
    if not (h>0 and rate>4*hcap and positive<.01 and growth>1):
        raise ValueError("Radiation-era certificate unavailable")
    C = r*a**4
    K = C + V*a**4*rate/(rate-4*hcap)
    minimum_max_radius = sqrt(2*C+mass)
    maximum_max_radius = sqrt(2*K+mass+K**2/minimum_max_radius**4)
    return dict(start_elapsed=z["t"],start_a=a,radius_factor=growth,additional_efolds=log(growth),
                minimum_later_maximum=minimum_max_radius, maximum_later_maximum=maximum_max_radius,
                upper_H2_over_2r=1+positive,lower_H2_over_2r=.99,
                min_material_radiation_fraction=z["rad_share"],four_H_upper=4*hcap)


def calculate(research):
    moving=runpy.run_path(str(HERE/"moving/check.py"))
    native=runpy.run_path(str(HERE/"calibrated/check.py"))
    result={}
    for name, rate, time in [("compact",.05,500.),("calibrated",.012,1500.)]:
        if name=="compact":
            y,checks=moving["drive"](.8,fine=True,decay_rate=rate)
            raw=moving["record"](y)
            end=dict(raw, mu=raw["mass"])
        else:
            launch=native["pulse"](research,4.7,"center",tighter=True,decay_rate=rate)
            end=launch["end"]
        row=history(end,rate,time)
        refined=history(end,rate,time,fine=True)
        for event_name in row["events"]:
            old=row["events"][event_name]
            new=refined["events"][event_name]
            if len(old)!=len(new) or any(abs(a["t"]-b["t"])>2e-6 for a,b in zip(old,new)):
                raise ArithmeticError("Event time refinement failed")
        if not(len(row["events"]["bounce"])==len(row["events"]["radiation_equals_vacuum"])==1
               and not row["events"]["maximum"] and not row["events"]["inner_cut"]):
            raise ArithmeticError("Registered expanding example failed")
        if abs(row["end"]["a"]/refined["end"]["a"]-1)>1e-7: raise ArithmeticError("Expansion did not converge")
        row["certificate"]=certificate(row["end"],end["mu"],rate)
        result[name]=row
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research),indent=2,sort_keys=True,allow_nan=False)+"\n")
