"""Instrument an otherwise identical live trajectory to classify noncollisional shear."""
from pathlib import Path
import runpy
import subprocess
import argparse
import hashlib
import json
import tempfile
from types import SimpleNamespace
import numpy as np


HERE=Path(__file__).resolve().parent

def build(live,research,work):
    api=runpy.run_path(str(live/'evolve.py'))
    api['build'](research,work)
    replace=api['replace_once']
    p=work/'solver.cpp'; c=p.read_text()
    c=replace(c,'int main(int argc,char** argv) {','''double directional_stress(double a,V u) {
    return (u.z*u.z-dot(u,u)/3.)/energy(a,u);
}
int main(int argc,char** argv) {
    long double born_shear=0., expansion_shear=0., magnetic_shear=0., electric_shear=0.;''')
    c=replace(c,'injection+=weight*energy(particles[n].birth_a,particles[n].u);',
              'born_shear+=weight*directional_stress(particles[n].birth_a,particles[n].u);\n            injection+=weight*energy(particles[n].birth_a,particles[n].u);')
    c=replace(c,'v.u=rotate(v.u,wave.b,a,.5*v.factor);',
              '''const double initial_shear=directional_stress(start,v.u), mid_shear=directional_stress(a,v.u);
            expansion_shear+=weight*(mid_shear-initial_shear);
            v.u=rotate(v.u,wave.b,a,.5*v.factor);
            magnetic_shear+=weight*(directional_stress(a,v.u)-mid_shear);''')
    c=replace(c,'v.u=rotate(next,wave.b,a,.5*v.factor);',
              '''const double after_e=directional_stress(a,next);
            electric_shear+=weight*(after_e-directional_stress(a,v.u));
            v.u=rotate(next,wave.b,a,.5*v.factor);
            const double after_b=directional_stress(a,v.u);
            magnetic_shear+=weight*(after_b-after_e);
            expansion_shear+=weight*(directional_stress(r[1],v.u)-after_b);''')
    c=replace(c,'collisions.save(argv[8]);','''collisions.save(argv[8]);
    std::ofstream terms(std::string(argv[13])+".terms");
    terms<<std::setprecision(20)<<born_shear<<" "<<expansion_shear<<" "<<magnetic_shear<<" "<<electric_shear<<"\\n";
    if(!terms) throw std::runtime_error("Missing directional stress increments");''')
    p.write_text(c)
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-I',str(live),str(p),'-o',str(work/'probe')],check=True)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def compare(root, dest, model, history):
    label=f"{model}-p14-n8192-s91283"
    baseline=root/label
    # Both trajectories are integrated on this host. Match all scientific arrays and the event sequence.
    for name in ("events.bin","snapshot.npz","RESULT.json"):
        if digest(baseline/name)!=digest(dest/name):
            raise ValueError(f"Instrumented {model} evolution differs in {name}")
    row=json.loads((dest/"RESULT.json").read_bytes())
    with np.load(history) as h:
        weight=float(np.interp(row["end"],h["t"],h["D"]))/(2*row["pairs"])
    values=np.loadtxt(dest/"events.bin.terms")
    terms=dict(zip(("birth","expansion","magnetic","electric"),values,strict=True))
    terms["collisions"]=row["all_events"]["comoving_shear_change"]*weight
    final=row["gas"]*row["Q"]
    noncollision=sum(values)
    residual=float(final-sum(terms.values()))
    if abs(residual)>3.e-11*max(1.,abs(final),abs(noncollision)):
        raise ValueError(f"Directional stress budget does not close: {residual}")
    return dict(label=label,particle_weight=weight,final_gas_energy=row["gas"],final_Q=row["Q"],
                final_directional_stress=final,comoving_shear_terms=terms,noncollision_total=noncollision,
                fractional_offset_of_noncollision_source=-terms["collisions"]/noncollision,
                final_minus_sum=residual,event_count=int(sum(row["events_counts"])),
                exact_match_to_local_primary=True)


def run(opts):
    api=runpy.run_path(str(HERE/"evolve.py"))
    with tempfile.TemporaryDirectory() as directory:
        work=Path(directory)
        build(HERE,opts.research,work)
        reports=[]
        for model in ("full","pole"):
            dest=work/model
            api["simulate"](SimpleNamespace(research=opts.research,history=opts.history,model=model,
                                            output=dest,end=7.05,power=14,steps=8192,seed=91283,binary=work/"probe"))
            reports.append(compare(opts.root,dest,model,opts.history))
    return dict(runs=reports)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("research","history","root","output"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(args),indent=2,allow_nan=False)+"\n")
