"""Reproduce the original post-formation three-mode inflow from initial radial fields."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import cumulative_trapezoid


INCOMING=runpy.run_path(str(Path(__file__).with_name("propagate.py")))["incoming"]
WEIGHTS=np.array([.04/np.sqrt(2),.04/np.sqrt(2),1.])


def case(name, birth_file, histories, age, scratch):
    with np.load(birth_file) as b, np.load(histories/(name+".npz")) as h:
        time=np.r_[b["t"][b["t"]<b["t"][0]+age],b["t"][0]+age]
        sample=lambda table,key:np.interp(time,table["t"],table[key])
        trace={k:sample(b,k) for k in ("a","H","e","p")}
        rows=b["geo"][:len(time)]
        reference_tube=sample(b,"tube_time")
        trace["t"]=time
        trace["E"]=WEIGHTS*np.column_stack([sample(h,k) for k in ("E1","E2","X")])
        reference=WEIGHTS*np.column_stack([sample(h,k) for k in ("I1","I2","incoming")])
        B=WEIGHTS*np.column_stack([sample(h,k) for k in ("B1","B2","B")])
        source_scale=float(b["source_scale"])
        if np.max(abs(b["state"][0,0,:,0]-reference[0]))>1e-12:
            raise ValueError("Original inward field disagrees with stored state")
        depth=float(b["depth"])
        geom_indices=np.flatnonzero(time<time[-1]-1e-13)
        shape=b["state"].shape[:2]
        report=dict(cells=shape[0],samples=len(time),depth=depth,birth=time[0],
                    start_tube=reference_tube[0],end_tube=reference_tube[-1])
        strength=float(np.max(abs(reference)))
        norms=np.max(abs(reference),axis=0)
        solutions={}
        settings=[("frozen",1,.65),("axial",1,.65)]
        if name.endswith("native"):
            settings.extend([("axial",1,.325),("axial",2,.65)])
        for metric,scale,cfl in settings:
            result=INCOMING(birth_file,trace,metric=metric,mesh_scale=scale,cfl=cfl,
                            scratch=scratch,geometry=(metric=="axial" and scale==1 and cfl==.65))
            inc=result["incoming"]
            label=f"{metric}_x{scale}_cfl{cfl}"
            diff=np.max(abs(reference-inc),axis=0)
            p=dict(maximum_inward_error_by_mode=diff.tolist(),
                   max_inward_error_over_mode_peak=(diff/np.maximum(norms,1e-24)).tolist(),
                   incoming_integrated_power=float(np.trapezoid(2.*np.sum(inc**2,axis=1),time)),
                   max_tube_clock_error=float(np.max(abs(reference_tube-result["tube_time"]))),
                   emitted_energy=result["emitted"][-1].tolist(),
                   maximum_wall_magnetic_error_by_mode=np.max(abs(2*result["wall_potential"]/trace["a"][:,None]**2-B),axis=0).tolist())
            if "geo" in result:
                g=result["geo"]; delta=np.max(abs(g[geom_indices]-rows[geom_indices]),axis=(0,1,2))
                p["maximum_parent_geometry_error_r_rx_u_N_Nx"]=delta.tolist()
                r,n,u,rx=(result[k] for k in ("outer_radius","outer_lapse","outer_u","outer_rx"))
                mu=r**2*(1+r**2+u**2-rx**2)
                i=result["outer_incoming"][:,-1];o=result["outer_outgoing"][:,-1]
                Btube=2*result["outer_potential"][:,-1]/r**2
                mdot=-4*n*r**3*((i*i+o*o-.5*Btube**2)*u-(i*i-o*o)*rx)
                predicted=cumulative_trapezoid(mdot,time,initial=0.)
                p["mass_transport_error_over_largest_absolute_transfer"]=float(np.max(abs(mu-mu[0]-predicted))/max(np.max(abs(predicted)),1e-30))
                p["max_outer_kinematic_integral_error"]=float(np.max(abs(r-r[0]-cumulative_trapezoid(n*u,time,initial=0))))
                p["min_lapse"]=float(np.min(result["min_lapse"]))
                if np.max(delta)>3e-6 or p["min_lapse"]<.99:
                    raise ValueError((name,"radial constraints",p))
            if "standard" in solutions and metric=="axial":
                p["max_change_from_axial_standard_over_ref_peak"]=float(np.max(abs(inc-solutions["standard"]))/strength)
            elif metric=="axial":
                solutions["standard"]=inc
            # Refining the spatial grid changes the ancestor's own numerical
            # propagation of the compact transverse source.
            tolerance=4e-5 if scale==1 else 1e-3
            if not np.all(diff<tolerance*np.maximum(norms,1e-12)) or p["max_tube_clock_error"]>1e-7:
                raise ValueError((name,label,"parent waveform",p))
            report[label]=p
        report.update(reference_incoming_integrated_power=float(np.trapezoid(2*np.sum(reference**2,axis=1),time)),
                      peak_parent_incoming_characteristics=norms.tolist(),late_source_amplitude_scale=source_scale)
        print("Checked parent",name,flush=True)
        return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("research","births","histories","scratch","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--jobs",type=int,default=2)
    parser.add_argument("--cases",nargs="+")
    args=parser.parse_args()
    age=json.loads((args.research/"HDBLAST_POSTBIRTH_LAUNCH_20261202/parent/results.json").read_text())["matched_age"]
    names=args.cases or sorted(p.stem for p in args.births.glob("*.npz"))
    if not args.cases and len(names)!=6: raise ValueError("Expected six formation states")
    with ThreadPoolExecutor(args.jobs) as pool:
        res=dict(zip(names,pool.map(lambda n:case(n,args.births/(n+".npz"),args.histories,age,args.scratch),names)))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(res,indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__=="__main__":main()
