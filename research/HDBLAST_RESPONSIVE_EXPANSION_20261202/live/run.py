"""Advance sourced shell gravity, the neutral fields, charged tracks and local Maxwell field."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import runpy
import subprocess
import tempfile

import numpy as np
from scipy.stats import qmc

HERE = Path(__file__).resolve().parent
LAUNCH = "HDBLAST_POSTBIRTH_LAUNCH_20261202"
AXIAL = "HDBLAST_AXIAL_CURRENT_20261121"
DRESSED = "HDBLAST_DRESSED_VECTOR_20261129"
VECTOR = "HDBLAST_VECTOR_PULSE_20261129"
POLAR = "HDBLAST_POLARIZATION_20261121"
COLUMNS = "t a H mu e p normal flux neutral_e neutral_p gas_e gas_p em phi pi Y born Ex Ey Ez Bx By Bz continuum_birth sampled_birth".split()


def build(research, work):
    dressed = runpy.run_path(str(research/DRESSED/"live/evolve.py"))
    dressed["build"](research/VECTOR/"live", research, work)
    text = (work/"solver.cpp").read_text()
    start = "        const double dt=r[0]-l[0],a=.5*(r[1]+l[1]),deta=dt/a;"
    end = "        if(j%stride==0 || j+1==table.size())record("
    if text.count(start)!=1 or text.count(end)!=1:
        raise ValueError("The inherited kinetic step has changed")
    (work/"particle_step.inc").write_text(text[text.index(start):text.index(end)])
    main_signature = "int main(int argc,char** argv) {"
    if text.count(main_signature)!=1:
        raise ValueError("The inherited K-matrix entry point has changed")
    (work/"kinetic_prelude.hpp").write_text(text[:text.index(main_signature)])
    binary = work/"responsive"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-I", str(work),
                    "-I", str(HERE.parent/"matter"), str(HERE/"responsive.cpp"), "-o", str(binary)], check=True)
    return binary


def ingredients(inputs, label, power, steps, api):
    end = inputs["t"][0] + api["published"]["matched_age"]
    table = api["fields"](inputs,end,steps,None)
    tags, d = api["births"](inputs,end,api["orbits"],power)
    scramble = api["orbits"]["SCRAMBLE"] + {12:1,13:71,14:121}[power]
    rng = qmc.Sobol(6,scramble=True,seed=scramble)
    draws = rng.random_base2(power+1)
    levels = d*(draws[:,0]+np.repeat([0.,1.], 2**power))
    quantiles = np.column_stack((levels,draws[:,4],2*np.pi*draws[:,5]))
    order = np.argsort(tags[:,0],kind="stable")
    geometry = np.interp(table[:,0],inputs["t"],inputs["H"])
    neutral = api["prepare"](inputs)
    initial = [neutral["phi"],neutral["pi"],neutral["Y"],inputs["e"][0]]
    return table, geometry, np.asarray(initial), tags[order], quantiles[np.argsort(levels)], d, neutral


def one(control, name, power, steps, seed, inputs, items, api, binary, where, traces):
    table,geom,initial,tags,draws,d,neutral = items
    with tempfile.TemporaryDirectory(dir=where) as temp:
        temp = Path(temp)
        for key,val in (("fields",table),("geometry",geom),("initial",initial),
                        ("archived_births",tags),("quantiles",draws)):
            val.tofile(temp/key)
        pair_weight=d/(2**power)
        scale=float(inputs["action"])/(6.*float(inputs["daughter_mass_L"])**3)
        subprocess.run(list(map(str,[binary,control,pair_weight,scale,seed,api["law"],
                                     neutral["action_over_m4"]])),cwd=temp,check=True)
        trac = np.fromfile(temp/"history").reshape(-1,len(COLUMNS))
        tracks = np.fromfile(temp/"tracks").reshape(-1,4)
        ct = np.loadtxt(temp/"counts")
        scheduler,limit = (temp/"events.schedule").read_text().split()
        ledger = [np.fromstring(line,sep=" ") for line in (temp/"ledger").read_text().splitlines()]
    h = dict(zip(COLUMNS,trac.T))
    if (not np.array_equal(h["t"],table[:,0]) or not np.isfinite(trac).all() or
            np.any(np.diff(h["born"])<0) or not len(tracks) or h["born"][-1]!=len(tracks)*pair_weight/2):
        raise ValueError("Incomplete live history")
    E = np.column_stack([h.pop("E"+a) for a in "xyz"])
    B = np.column_stack([h.pop("B"+a) for a in "xyz"])
    h["E"], h["B"] = E,B
    label=f"{name}-{power}-{steps}-{seed}-{control}"
    if traces is not None:
        traces.mkdir(exist_ok=True,parents=True)
        np.savez(traces/(label+".npz"),**h)
    a=h["a"][-1]; H=h["H"][-1]
    density=h["gas_e"]-h["born"]/h["a"]**3
    residual=(h["H"]**2+1./h["a"]**2-h["e"]*(2+h["e"])-h["mu"]/h["a"]**4)/h["H"]**2
    regular=1+h["e"]
    min_Y = float(np.min(h["Y"]))
    gas_work, birth, expansion, _, _ = ledger[-1]
    field_err = ledger[1]-ledger[0]-ledger[2]+ledger[3]+ledger[4]
    ledger_error = max(max(abs(field_err)),max(abs(ledger[4]-ledger[5])),abs(gas_work-birth-expansion-sum(ledger[5])))
    ledger_error/=max(1,gas_work,sum(ledger[0]))
    pop_error = float(np.max(np.abs((h["Y"][0]-h["Y"])-h["born"])) / pair_weight)
    birth_difference=h["sampled_birth"]-h["continuum_birth"]
    if control!="archive" and np.max(abs(birth_difference)) > 3*pair_weight*1.05*np.max(h["a"]):
        raise ValueError("Sampled birth energy differs from continuum depletion by over three pair energies")
    if (max(ct[7:9])>1e-10 or max(ct[9:11])>1+1e-12 or ledger_error>2e-10
            or float(limit)>256 or min_Y<0 or np.min(regular)<=0):
        raise ValueError(f"{label} violates the physical solver domain")
    if control!="archive" and pop_error>1.000001:
        raise ValueError("More than one stratified pair of discrepancy in cumulative population")
    ref = api["reference"].get((name,power,steps,seed))
    if control=="archive" and ref is not None:
        if (scheduler!=ref["schedule"] or not np.array_equal(ct[3:6],ref["events_by_charge"])
                or not math.isclose(density[-1],ref["kinetic_density"],rel_tol=3e-11)):
            raise ValueError("Inherited numerical kernel does not reproduce the original control")
    if control in ("live","common_mass") and np.max(abs(residual))>3e-4:
        raise ValueError(f"Friedmann residual {np.max(abs(residual))} in {label}")
    p=tracks[:,1:]
    en=np.sqrt(1.+np.sum(p*p,axis=1))
    w=pair_weight/(2*a**3)
    P=[[w*math.fsum(p[:,i]*(p[:,j]/en)) for j in range(3)] for i in range(3)]
    q=[w*math.fsum(p[:,i]) for i in range(3)]
    angular=dict(Pgas=P,qgas=q,E=E[-1].tolist(),B=B[-1].tolist(),K=2.54,H=H,
                 gas_energy=h["gas_e"][-1])
    if not np.isclose(np.trace(P)/3,h["gas_p"][-1],rtol=2e-12):
        raise ValueError("Scalar pressure does not match final charged tracks")
    row=dict(history=name,control=control,log2_pairs=power,steps=steps,seed=seed,age=h["t"][-1]-h["t"][0],
             final_radius=a,final_H=H,terminal_kinetic_density=density[-1],final_neutral_rest_depleted=h["Y"][0]-h["Y"][-1],
             final_sampled_rest=h["born"][-1],pair_rest_weight=pair_weight,
             continuum_comoving_birth_energy=h["continuum_birth"][-1],
             sampled_comoving_birth_energy=h["sampled_birth"][-1],
             peak_birth_energy_difference_over_final_birth_energy=float(np.max(abs(birth_difference))/h["continuum_birth"][-1]),final_tracks=len(tracks),
             max_population_discrepancy_in_pairs=pop_error,max_relative_constraint=float(np.max(abs(residual))),
             final_relative_constraint=residual[-1],initial_mu=h["mu"][0],final_mu=h["mu"][-1],initial_H=h["H"][0],
             angular_input=angular,collisions=ct[3:6].astype(int).tolist(),proposals=ct[:3].astype(int).tolist(),
             schedule=scheduler,max_pair_energy_over_M=float(limit),relative_energy_ledger_error=ledger_error,
             series_columns=["age","radius","H","local_kinetic_density","friedmann_residual_over_H2"],
             series=np.column_stack((h["t"]-h["t"][0],h["a"],h["H"],density,residual))[::steps//64].tolist())
    print(label, f"a={a:.9g} H={H:.9g} kinetic={density[-1]:.8g} C/H^2={residual[-1]:.5g}",flush=True)
    return row


def calculate(research,histories,cases,jobs,traces,quick):
    prior=runpy.run_path(str(research/LAUNCH/"particles/run.py"))
    src=runpy.run_path(str(HERE.parent/"matter/source.py"))
    published=json.loads((research/LAUNCH/"particles/results.json").read_text())
    api=dict(published=published,reference={(r["history"],r["power"],r["steps"],r["seed"]):r
                 for r in published["rows"] if r["collisions"]},
             orbits=runpy.run_path(str(research/POLAR/"orbits/pairs.py")),
             fields=runpy.run_path(str(research/AXIAL/"live/evolve.py"))["field_table"], births=prior["birth_inputs"],
             prepare=src["prepare"],law=research/DRESSED/"live/DRESSED.txt")
    rows=[]
    with tempfile.TemporaryDirectory(prefix="hd-react-") as temp:
        work=Path(temp)
        binary=build(research,work)
        for label in cases:
            with np.load(histories/(label+".npz")) as data: h=dict(data)
            settings=[(12,2048,18431)]
            if label.endswith("double") and not quick: settings.extend([(12,2048,18437),(12,2048,18451)])
            if label.endswith("quad") and not quick: settings.extend([(13,4096,70163),(13,8192,70163)])
            for power,steps,seed in settings:
                items=ingredients(h,label,power,steps,api)
                controls=["fixed","live"]
                if seed==18431 or (power,steps)==(13,4096):
                    controls.append("archive")
                if label.endswith("quad") and steps==4096:
                    controls.append("common_mass")
                with ThreadPoolExecutor(max_workers=jobs) as pool:
                    runs=[pool.submit(one,c,label,power,steps,seed,h,items,api,binary,work,traces) for c in controls]
                    rows.extend(f.result() for f in runs)
    return {"rows":rows}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,default=HERE.parents[1])
    parser.add_argument("--histories",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--jobs",type=int,default=2)
    parser.add_argument("--traces",type=Path)
    parser.add_argument("--quick",action="store_true")
    parser.add_argument("--cases",nargs="+",default=[f"{a}_{m}" for m in ("native","double","quad") for a in ("a1000","a1001")])
    args=parser.parse_args()
    if args.jobs<1: parser.error("--jobs must be positive")
    result=calculate(args.research.resolve(),args.histories,args.cases,args.jobs,args.traces,args.quick)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
