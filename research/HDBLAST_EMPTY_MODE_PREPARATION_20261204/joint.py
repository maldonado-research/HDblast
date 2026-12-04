"""Launch the original native source with the charged, coasted joint state and continue the slow port."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from math import atan2
import os
from pathlib import Path
import runpy
import subprocess

import numpy as np

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research",type=Path,required=True)
    p.add_argument("--input",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=4)
    args=p.parse_args()
    research=args.research.resolve(); work=args.work.resolve();work.mkdir(parents=True,exist_ok=True)
    study=research/"HDBLAST_DYNAMIC_RESERVOIR_20261204"
    carry=runpy.run_path(str(study/"supply/carry.py"))
    native=runpy.run_path(str(study/"native/check.py"))
    density=runpy.run_path(str(study/"density/check.py"))
    inputs=json.loads(args.input.read_bytes())["continuations"]
    hold=json.loads((research/"HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json").read_bytes())
    original=[r for r in hold["rows"] if r["status"]=="upper_radius_limit"]
    binary=build(carry,work)
    rows={}
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        fs=[pool.submit(simulate,binary,native,density,research,work,row,inputs[row["case"]])
            for row in original]
        for f in as_completed(fs):
            label,row=f.result(); rows[label]=row
            print(label,row["status"],row["final"]["t"],row.get("receiver",{}).get("primary",{}).get("first_radiation_majority"),flush=True)
    args.output.write_text(json.dumps(dict(rows=rows),indent=2,sort_keys=True,allow_nan=False)+"\n")

def build(carry,work):
    carry["build"](work)
    source=(work/"carry.cpp").read_text()
    def change(old,new):
        nonlocal source
        if source.count(old)!=1: raise ValueError("Ambiguous source marker: "+old)
        source=source.replace(old,new)
    change('argc != 44','argc != 49')
    old='''    const double source_scale=std::sqrt(2.*initial.r*source_sheet.initial_energy);
    y[SOURCE_Q]=c1*y[SOURCE_Q];
    y[SOURCE_Q2]=c2*source_scale/source_sheet.omega2;'''
    new='''    const double U0=std::stod(argv[48]), radius=initial.r;
    const double cx=std::stod(argv[44]), ux=std::stod(argv[45]);
    const double cy=std::stod(argv[46]), uy=std::stod(argv[47]);
    y[SOURCE_Q]=std::sqrt(2*radius*U0)*cx/source_sheet.omega;
    y[SOURCE_P]=std::sqrt(2*U0/radius)*ux;
    y[SOURCE_Q2]=std::sqrt(2*radius*U0)*cy/source_sheet.omega2;
    y[SOURCE_P2]=std::sqrt(2*U0/radius)*uy;
    source_sheet.initial_energy=source_sheet.kinetic(radius,y[SOURCE_P],y[SOURCE_P2])
        +source_sheet.potential(radius,y[SOURCE_Q],y[SOURCE_Q2]);'''
    change(old,new)
    change('    out["steps"] = steps;', '''    out["launch_r"]=radius;
    out["launch_I"]=source_sheet.incoming(radius,std::sqrt(2*U0/radius)*ux,std::sqrt(2*U0/radius)*uy);
    out["launch_q1"]=initial_q; out["launch_q2"]=initial_q2;
    out["launch_p1"]=std::sqrt(2*U0/radius)*ux;out["launch_p2"]=std::sqrt(2*U0/radius)*uy;
    out["steps"] = steps;''')
    cpp=work/"joint.cpp";cpp.write_text(source); binary=work/"joint"
    subprocess.run([os.environ.get("CXX","g++"),"-O3","-std=c++17",*[f"-I{h}" for h in carry["HEADERS"]],cpp,"-o",binary],check=True)
    return binary

def native_ledger(d, slow_energy, total):
    """Check two identical emitting tubes in local proper-energy units."""
    source = {key: d[key] for key in (
        "source_U0", "end_source_energy", "tube_incident_proper_energy",
        "tube_returned_proper_energy", "end_transmitted", "end_load", "end_expansion"
    )}
    signed_residual = (2 * (source["end_source_energy"] - source["source_U0"])
                       + source["tube_incident_proper_energy"] - source["tube_returned_proper_energy"]
                       + source["end_transmitted"] + source["end_load"] - source["end_expansion"])
    launch_residual = source["source_U0"] + slow_energy - total
    if abs(signed_residual) > 1e-7 or abs(launch_residual) > 2e-12 or abs(d["launch_I"]) > 2e-13:
        raise ArithmeticError("Native endpoint energy balance or initial zero-current condition failed")
    return dict(**source, pooled_signed_residual=signed_residual, launch_allocation_residual=launch_residual)


def simulate(binary,native,density,research,work,row,prep):
    label=row["label"]
    # The first 43 positional arguments are the inherited #216 native interface.
    settings=native["input_args"](row["grid"],row["angle_radians"],"disabled",os.devnull,research)[:43]
    settings[3]="30."
    high=prep["high1_quadratures"]+prep["high2_quadratures"]
    u0=row["U0"]
    settings.extend(map(str,(*high,u0)))
    response=subprocess.run([binary,*settings],capture_output=True,text=True)
    if response.returncode: raise RuntimeError(f"{label}: {response.stderr}")
    (work/(label+".log")).write_text(response.stdout)
    d={z[0]:float(z[1]) for l in response.stdout.splitlines() if len(z:=l.split())==2}
    final={k.removeprefix("final_"):v for k,v in d.items() if k.startswith("final_")}
    M=np.array([[d["xx"],d["xu"]],[d["ux"],d["uu"]]])
    W=np.array([[d["wxx"],d["wxu"]],[d["wxu"],d["wuu"]]])
    resid=float(np.linalg.norm(M.T@M-np.eye(2)-W))
    if max(abs(d["launch_I"]),abs(d["source_U0"]-prep["high_energy_total"]),resid)>2e-8:
        raise ArithmeticError("Initial current, high-energy initialization, or slow source ledger failed")
    if max(d["source_balance_error"],d["friedmann_error"])>=1e-7:
        raise ArithmeticError("Native geometrical or source balance failure")
    status=next((n for n,k in (("upper_radius_limit","stop_radius_limit"),
                ("continuation_guard","continuation_guard"),("source_reentry","source_reentry_stop"),
                ("contracting_radius_floor","stop_contraction_limit"),("turnaround","stop_turnaround"))
                 if d.get(k)), "other_native_stop")
    dustmin=d.get("min_armed_dust")
    closed=d["pre_average_max_phi"]<=.04 and (dustmin is None or dustmin>=1.45e-9)
    actual=M@np.asarray(prep["slow_unit_quadratures"])
    result=dict(prepared=prep,status=status,final=final,gate_stayed_closed=closed,
                min_armed_dust=dustmin,first_above_04=d.get("first_above_04"),
                pre_average_max_phi=d["pre_average_max_phi"],native_guard=d.get("continuation_guard"),
                transfer=M.tolist(),native_steps=int(d["steps"]),signed_expansion_work_matrix=W.tolist(),
                slow_energy_at_endpoint=prep["slow_energy"]*float(actual@actual),
                slow_phase_at_endpoint=atan2(actual[1],actual[0]),slow_ledger_error=resid,
                native_launch={k[7:]:v for k,v in d.items() if k.startswith("launch_")},
                native_checks={k:d[k] for k in ("source_balance_error","friedmann_error","source_moment_error",
                              "driver_balance_error","surface_balance_error","sheet_balance_error","gas_balance_error")},
                high_energy_native=d["source_U0"],end_high_energy=d["end_source_energy"])
    result["native_high_source_ledger"] = native_ledger(d, prep["slow_energy"], u0)
    result["native_geometry"] = {k:d[k] for k in ("initial_bulk_mass", "min_lapse",
         "min_bulk_mass", "min_radial_gradient_norm", "min_wall_radius", "max_wall_radius")}
    path=work/(label+".json")
    path.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    if status=="upper_radius_limit" and closed:
        result["receiver"]={name:density["trial"](final,.111,M,prep["slow_phase"],energy=prep["slow_energy"],**kw)
              for name,kw in (("primary",{}),("port_off",dict(port=0.)),("axial_off",dict(strength=0.)))}
        path.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    return label,result

if __name__=="__main__": main()
