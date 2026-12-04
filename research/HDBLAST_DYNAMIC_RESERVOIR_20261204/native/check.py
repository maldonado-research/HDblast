"""Evolve both scalar fields, both electromagnetic ports and the 5D collar from launch."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from prepare import prepare

BOOST=Path("HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/boost")
HEADERS=(BOOST,Path("HDBLAST_POLARIZATION_EMITTER_20261203/live"),
         Path("HDBLAST_CONTRACTING_CONTINUATION_20261203/live"))
PARENT_DIR="HDBLAST_EMITTER_INTERFERENCE_20261203/runs"
B=.0003
V0=.111
BARRIER=V0*B**3*(2.-B)/(1.-2.*B)
TRACE_COLS=69
T,A,PHI,PI,I,X,BMAG,H,MU,RHO=0,17,18,19,21,23,24,26,27,29
Y,VEL,QWORK,HEAT,HWORK=53,54,55,56,57
RAD,S,W,Q_CHARGE,FILL,PHI_AXIAL,PHI_GAUGE,Q_POT=60,62,63,64,65,66,67,68
MODES={"disabled":0,"ungated":1,"gated":2,"half_coupling":2,"double_coupling":2,"empty_emitter":2}
BALANCES=("friedmann_error","source_balance_error","surface_balance_error","sheet_balance_error",
          "driver_balance_error","fluid_balance_error","trigger_balance_error","potential_balance_error")


def build(binary,research):
    cpp=binary.with_suffix(".cpp")
    prepare(research,cpp)
    subprocess.run([os.environ.get("CXX","g++"),"-std=c++17","-O3",
                    *[f"-I{research/p}" for p in HEADERS],cpp,"-o",binary],check=True)


def input_args(grid,angle,mode,trace,research):
    n={"quad_mesh":96,"oct_mesh":192}[grid]
    factor={"half_coupling":.5,"double_coupling":2.}.get(mode,1.)
    # Disabled q=0 reduces exactly to #216. Reproduce the first complete ramp,
    # then use the published #216 continuation for its large-radius endpoint.
    end={"disabled":.07,"empty_emitter":.5}.get(mode,1.)
    fluence=0. if mode=="empty_emitter" else .0615
    args=[n,.002,.123,end,.4998200679213546,3.978390411532412,.04,n//4,.08,2.5,0,
          .53,.003,.95,1.05,.5265,.003,.36,.01,3400.,.05,120.,4.e12,2.e-15,.03,6.e-14,40.,1.e7,18.,
          2,1.0415592372880226e54,research/BOOST/"BOOST_TABLE.dat",1,3,1511.7043847258083,
          0.,trace,66.53692346204019,6046.817538903233,116.64192840712242,fluence,
          math.cos(angle),math.sin(angle),MODES[mode],factor]
    return list(map(str,args))


def analyze(d,z,mode,evidence):
    if not np.isfinite(z).all() or np.any(np.diff(z[:,T])<=0) or z[0,T]!=0:
        raise ValueError("Invalid native trace")
    if np.min(z[:,W]) < -1.e-14 or np.min(z[:,RAD]) < -1.e-14:
        raise ArithmeticError("Negative potential or radiation energy in evolution")
    errors={key:d[key] for key in BALANCES}
    if max(errors.values())>1e-7:
        raise ArithmeticError(f"Failed native energy or geometry diagnostic: {errors}")
    status=("contracting_radius_floor" if d["stop_contraction_limit"] else
            "marginal_sphere" if d.get("continuation_guard")==1 else
            "native_guard_"+str(int(d["continuation_guard"])) if "continuation_guard" in d else
            "fixed_end")
    out={"status":status,"checks":errors,"step_count":int(d["steps"]),"source_initial_energy":d["source_U0"],
         "minimum_bulk_mass":d["min_bulk_mass"],"minimum_lapse":d["min_lapse"],
         "minimum_radial_gradient_norm":d["min_radial_gradient_norm"],
         "minimum_combined_potential":d["min_combined_potential"],
         "max_ramp":d["max_ramp"],"max_actual_potential":d["max_actual_potential"],
         "peak_radiation_fraction":d["peak_radiation_fraction"],"max_q_over_F":d["max_q_over_F"],
         "min_q_over_F":d["min_q_over_F"],"maximum_H_sampled":float(z[:,H].max()),
         "saddle_crossings_up":int(d.get("saddle_crossings_up",0)),
         "saddle_crossings_down":int(d.get("saddle_crossings_down",0)),
         "angular_emitter_preparation":evidence["case"]}
    if "continuation_guard" in d:
        out["guard_bracket"]={side:{"time":d[f"evt_guard_{side}_t"],"a":d[f"evt_guard_{side}_a"],
                                    "min_gradient_norm":d[f"guard_{side}_f_min"]}
                              for side in ("left","right")}
    out["gauge_diagnostics"]={k:d[k] for k in ("gauge_gradient_error","gauge_gradient_scale",
                                                "gauge_radial_integral_error","boundary_A_error")}
    for key in ("peak_radiation_time","peak_radiation_radius","peak_radiation_H","max_q_time",
                "last_active_time"):
        if key in d:out[key]=d[key]
    def energy_state(row):
        return dict(time=row[T],a=row[A],H=row[H],mu=row[MU],phi=row[PHI],pi=row[PI],s=row[S],
                    W=row[W],q_over_F=B*row[Y],qdot=row[VEL],rho=row[RHO],radiation=row[RAD],
                    q_axial_work=row[QWORK],q_heat=row[HEAT],q_expansion_work=row[HWORK],
                    phi_to_potential=row[FILL],q_to_potential=row[Q_POT],phi_axial_work=row[PHI_AXIAL],
                    phi_gauge_work=row[PHI_GAUGE],q_excess_charge_work=row[Q_CHARGE])
    out["terminal"]=energy_state(z[-1])
    for level in ("saddle","well"):
        if level+"_time" not in d: continue
        ev={key[len(level)+1:]:v for key,v in d.items() if key.startswith(level+"_") and not key.startswith(level+"_crossings")}
        if ev["right"] < ev["time"] or ev["left"] > ev["time"] or ev["rho"]<=0:
            raise ArithmeticError("Invalid native first crossing")
        ev["potential_fraction_of_total_wall_energy"]=ev["W"]/ev["rho"]
        ev["barrier_above_false_state"]=ev["S"]*BARRIER
        out["first_"+level]=ev
    if mode=="empty_emitter":
        if d["source_U0"]!=0. or out["status"]!="fixed_end":
            raise ArithmeticError("Empty original emitter or vacuum continuation failed")
        # Exact unilluminated closed shell, up to any earlier finite-collar guard.
        time=z[:,T]; a2=4.-time**2; hubble=-time/a2
        null_columns=[5,6,7,8,9,10,11,12,13,14,15,16,PHI,PI,20,I,22,X,BMAG,RHO,30,37,
                      50,51,Y,VEL,QWORK,HEAT,HWORK,RAD,S,W,Q_CHARGE,FILL,PHI_AXIAL,PHI_GAUGE,Q_POT]
        out["vacuum_check"]={"max_abs_a_squared_residual":float(np.max(np.abs(z[:,A]**2-a2))),
                             "max_abs_H_residual":float(np.max(np.abs(z[:,H]-hubble))),
                             "max_abs_mu_residual":float(np.max(np.abs(z[:,MU]-4.))),
                             "max_abs_matter_wave_and_source_fields":float(np.max(np.abs(z[:,null_columns]))),
                             "final_neutral_action":float(z[-1,37])}
        if (max(out["vacuum_check"].values())>1e-9 or
                out["vacuum_check"]["max_abs_matter_wave_and_source_fields"]>0.):
            raise ArithmeticError("Unilluminated solver failed exact vacuum solution")
    elif mode=="disabled":
        old_event=evidence["events"]["barrier_exit"]
        if np.max(np.abs(z[:,[Y,VEL,RAD]]))!=0. or d["max_ramp"]!=1.:
            raise ArithmeticError("Unforced q=0 failed the parent null model")
        time=z[:,T]
        for side in ("left","right"):
            ref=old_event[side]
            if abs(np.interp(ref["t"],time,z[:,PHI])-ref["phi"])>1e-8:
                raise ArithmeticError("Disabled solver failed the original first ramp timing")
        out["archived_parent_terminal_radius"]=evidence["final"]["a"]
        out["archived_parent_status"]=evidence["status"]
    else:
        li=np.flatnonzero((z[:-1,Y]>=1.) & (z[1:,Y]<1.))
        if len(li):
            j=int(li[0])
            weight=(1.-z[j,Y])/(z[j+1,Y]-z[j,Y])
            out["first_saddle_recross_down"]=energy_state(z[j]+weight*(z[j+1]-z[j]))
        if mode=="gated" and ("first_saddle" not in out or "first_well" in out or not len(li)):
            raise ArithmeticError("Primary first excursion changed topology")
    return out


def sampled_curve(z):
    times=[0.,.002,.006,.01,.012,.014,.0145,.015,.016,.018,.02,.022,.024,.026,.028,.03,
           .035,.04,.045,.05,.055,.06,.07,.08,.1,.15,.2,.25,.3,.4,.5,.6,.7]
    times=[t for t in times if t<z[-1,T]]+[z[-1,T]]
    return [[t,*[float(np.interp(t,z[:,T],z[:,k])) for k in (A,H,PHI,S,W)],
             B*float(np.interp(t,z[:,T],z[:,Y])),float(np.interp(t,z[:,T],z[:,RAD])),
             float(np.interp(t,z[:,T],z[:,RHO]))] for t in times]


def calculate(research, response_traces, jobs=2):
    source=json.loads((research/PARENT_DIR/"holdout.json").read_text())
    evidence={(row["grid"],row["case"]):row for row in source["rows"] if row["status"]=="upper_radius_limit"}
    cases=[(g,a,m) for g in ("quad_mesh","oct_mesh") for a in ("center","half_positive")
           for m in ("gated","ungated","disabled")]
    # Exploratory coupling sensitivity after the primary run.
    cases += [(g,"center",m) for g in ("quad_mesh","oct_mesh") for m in ("half_coupling","double_coupling")]
    cases += [(g,"center","empty_emitter") for g in ("quad_mesh","oct_mesh")]
    traces={}
    result={}
    curves={}
    with tempfile.TemporaryDirectory(prefix="hdblast-charge-") as tmp:
        work=Path(tmp)
        binary=work/"native"
        build(binary,research)
        def run(case):
            grid,angle,mode=case
            tag="_".join(case)
            history=work/(tag+".bin")
            settings=input_args(grid,source["selected_angles"][angle],mode,history,research)
            proc=subprocess.run([binary,*settings],check=True,capture_output=True,text=True)
            d={k:float(v) for k,v in (line.split() for line in proc.stdout.splitlines())}
            z=np.fromfile(history,dtype=np.float64).reshape(-1,TRACE_COLS)
            history.unlink()
            row=analyze(d,z,mode,evidence[(grid,angle)])
            partial=None
            if angle=="center" and mode=="disabled":
                stop=np.searchsorted(z[:,T],.05)+1
                partial=z[:stop,[T,A,H,PHI,X,BMAG]].copy()
            curve=sampled_curve(z) if grid=="oct_mesh" and angle=="center" and mode in ("gated","ungated","disabled") else None
            return tag,row,grid,partial,curve
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for label,row,grid,history,curve in pool.map(run,cases):
                result[label]=row
                if history is not None:traces[grid]=history
                if curve is not None:curves[label]=curve
    for angle in ("center","half_positive"):
        for mode in ("gated","ungated"):
            lo=result[f"quad_mesh_{angle}_{mode}"];hi=result[f"oct_mesh_{angle}_{mode}"]
            if lo["status"]!=hi["status"] or abs(lo["first_saddle"]["time"]-hi["first_saddle"]["time"])>1e-7:
                raise ArithmeticError("Original two radial resolutions disagree on early crossing or termination class")
    for mode in ("half_coupling","double_coupling"):
        lo=result[f"quad_mesh_center_{mode}"];hi=result[f"oct_mesh_center_{mode}"]
        if lo["status"]!=hi["status"] or abs(lo["first_saddle"]["time"]-hi["first_saddle"]["time"])>1e-7:
            raise ArithmeticError("Sensitivity check changed termination or crossing class on the finer mesh")
    if response_traces:
        response_traces.parent.mkdir(parents=True,exist_ok=True)
        np.savez_compressed(response_traces,**traces)
    return dict(runs=result,curve_columns=["tau","a","H","phi","S","W","q_over_F","radiation","rho"],
                center_fine_curves=curves)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--research",type=Path,default=HERE.parents[1])
    p.add_argument("--response-traces",type=Path)
    p.add_argument("--jobs",type=int,default=2)
    args=p.parse_args()
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(calculate(args.research.resolve(),args.response_traces,args.jobs),
                                      sort_keys=True,indent=2,allow_nan=False)+"\n")
