"""Replay the first #216 illumination with either release operator present from launch."""

import argparse
import hashlib
import json
from math import exp, sqrt, tanh
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parents[1] / "HDBLAST_EMITTER_INTERFERENCE_20261203" / "runs"
FIXTURE = "428a43efbbe6530c2af0a54c2842376fb66ae9255d63812d8bd66cabb9e1587b"


def parameters(name, vacuum):
    b, strength, axial = {"even": (.0002, 1., 0.), "axial": (.0003, 0., 2e5),
                           "disabled": (.0003, 0., 0.)}[name]
    scale = 12*vacuum/(1-2*b)
    field_width = sqrt(scale*b)/4
    return b, strength, axial, field_width*b, vacuum*b**3*(2-b)/(1-2*b)


def replay(trace, vacuum, late_k, operator, sheet, stride=1, subdivisions=1, zero_input=False):
    select = np.unique(np.r_[np.arange(0,len(trace),stride),len(trace)-1])
    trace = trace[select]
    b, strength, axial, qb, barrier = parameters(operator,vacuum)
    y = np.zeros(9)

    def local(z, env):
        _, _, I, X0, B0, base = env
        rel = tanh(z[0])
        gain = exp(strength*rel)
        k = (late_k if sheet == "late_coefficient" else base)*gain
        if sheet == "prescribed_fields":
            B, X = B0, X0
        else:
            B, X = z[2], z[3]/k
        if zero_input: I=0.
        force = k*strength*(1-rel*rel)*(X*X-B*B)/(2*qb) + 2*axial*B*X
        return I,X,B,k,gain,force

    def rhs(z, env, slope):
        a,H,_,_,_,_=env
        I,X,B,k,gain,force = local(z,env)
        v=qb*z[1]
        S=k*(X*X+B*B)/2
        external=0. if sheet == "late_coefficient" else -.5*gain*slope*(X*X-B*B)
        return np.array([z[1],force/qb-16*z[0]*(1-z[0])*(1-b*z[0])-(3*H+4)*z[1],
                         2*X/a-2*H*B, -2*H*z[3]-2*k*B/a-2*(X-2*I)-2*axial*B*v,
                         2*I**2,2*(X-I)**2,external,3*H*(v*v+4*S/3)+4*v*v,force*v])

    def step(z, dt, start, end, slope):
        middle=.5*(start+end)
        k1=rhs(z,start,slope)
        k2=rhs(z+.5*dt*k1,middle,slope)
        k3=rhs(z+.5*dt*k2,middle,slope)
        k4=rhs(z+dt*k3,end,slope)
        return z+dt/6*(k1+2*k2+2*k3+k4)

    max_x_err=0.
    for left,right in zip(trace,trace[1:]):
        dt=(right[0]-left[0])/subdivisions
        delta=(right[1:]-left[1:])/subdivisions
        slope=delta[-1]/dt
        for j in range(subdivisions):
            env=left[1:]+j*delta
            following=step(y,dt,env,env+delta,slope)
            if following[0]>=1 and y[0]<1:
                low,high=0.,1.
                for _ in range(34):
                    mid=.5*(low+high)
                    test=step(y,dt*mid,env,env+mid*delta,slope)
                    if test[0]<1: low=mid
                    else:high=mid
                z=step(y,dt*high,env,env+high*delta,slope)
                contact=env+high*delta
                I,X,B,k,_,_=local(z,contact)
                new_energy=barrier+.5*(qb*z[1])**2
                result=dict(time=left[0]+(j+high)*dt, radius=contact[0],
                            canonical_velocity=qb*z[1],
                            scalar_energy_above_false_state=new_energy,
                            received_gross_fluence=z[4],
                            scalar_to_incident_energy=new_energy/z[4],
                            coupled_minus_native_outgoing_over_incident=(X-contact[3])/I)
                if sheet!="prescribed_fields":
                    expense = new_energy+k*(X*X+B*B)/2+z[7]
                    ledger = (expense-z[4]+z[5]-z[6])/z[4]
                    if abs(ledger)>2e-6:
                        raise ArithmeticError(f"Local energy closure failed: {ledger}")
                    result["outgoing_to_incident_fluence"]=z[5]/z[4]
                    result["prescribed_coefficient_work_over_incident"]=z[6]/z[4]
                return result
            y=following
            if operator=="disabled" and not zero_input:
                calc=local(y, env+delta)[1]
                max_x_err=max(max_x_err,abs(calc-(env+delta)[3]))
    if not np.isfinite(y).all():
        raise ArithmeticError("Nonfinite early replay")
    result=dict(crossed=False, final_q_over_saddle=y[0], max_abs_electric_error=max_x_err)
    if operator=="disabled" and not zero_input and max_x_err>5e-4:
        raise ArithmeticError("Disabled local sheet failed to reproduce the native field")
    return result


def run():
    raw=(HERE/"history.npz").read_bytes()
    if hashlib.sha256(raw).hexdigest()!=FIXTURE:
        raise ValueError("Historical trace digest mismatch")
    rows=json.loads((PARENT/"holdout.json").read_text())["rows"]
    vacuum=json.loads((PARENT/"plateau.json").read_text())["plateau_potential"]
    output={}
    with np.load(HERE/"history.npz", allow_pickle=False) as traces:
        for row in rows:
            if row["status"]!="upper_radius_limit":
                continue
            label=row["label"]
            history=traces[label]
            state=row["final"]
            late_k=2*state["sheet"]/(state["X"]**2+state["B"]**2)
            if (not np.isfinite(history).all() or min(np.diff(history[:,0]))<=0 or history[0,0]!=0
                    or max(np.abs(history[0,[3,4,5]])) != 0 or history[-1,0] < .0032):
                raise ValueError("Invalid original source data")
            results={}
            for op in ("even","axial"):
                results[op]={cl:replay(history,vacuum,late_k,op,cl)
                             for cl in ("prescribed_fields","local_sheet","late_coefficient")}
                if not all("time" in val for val in results[op].values()):
                    raise ArithmeticError("Missing registered early crossing")
                if label=="oct_mesh_center":
                    zero=replay(history,vacuum,late_k,op,"local_sheet",stride=8,zero_input=True)
                    if zero["crossed"] or zero["final_q_over_saddle"]!=0:
                        raise ArithmeticError("Absent incident field produced activation")
                    ref=results[op]["local_sheet"]
                    for st,sub in ((4,1),(1,2)):
                        repeat=replay(history,vacuum,late_k,op,"local_sheet",stride=st,subdivisions=sub)
                        if (abs(repeat["time"]-ref["time"])>2e-8
                                or abs(repeat["canonical_velocity"]/ref["canonical_velocity"]-1)>3e-4):
                            raise ArithmeticError("Crossing failed temporal refinement bounds")
            null=replay(history,vacuum,late_k,"disabled","local_sheet")
            output[label]=dict(operators=results, disabled=null,
                               samples=len(history), max_time_step=max(np.diff(history[:,0])))
    if len(output)!=4:
        raise ValueError("Incomplete previous preparations")
    for prep in ("center","half_positive"):
        for op in ("even","axial"):
            reference=output["oct_mesh_"+prep]["operators"][op]["local_sheet"]["time"]
            duplicate=output["quad_mesh_"+prep]["operators"][op]["local_sheet"]["time"]
            if abs(reference-duplicate)>4e-9:
                raise ArithmeticError("Local-sheet crossing failed the radial mesh check")
    return dict(early_starts=output)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(run(),indent=2,sort_keys=True,allow_nan=False)+"\n")
