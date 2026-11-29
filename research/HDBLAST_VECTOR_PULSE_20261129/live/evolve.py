"""Evolve the previously specified HDblast pulse with narrower vector scattering."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"Unexpected parent solver near {old}")
    return source.replace(old, new)


def build(research, folder):
    polarization = research / "HDBLAST_POLARIZATION_20261121"
    axial = research / "HDBLAST_AXIAL_CURRENT_20261121"
    original = (polarization / "feedback/homogeneous.cpp").read_text()
    prefix, marker, _ = original.partition("int main(int argc,char** argv)")
    if not marker:
        raise ValueError("Particle vector types missing from parent solver")
    code = (axial / "live/solver.cpp").read_text()
    code = replace_once(code, '#include "collide.hpp"', '#include "collide.hpp"\n#include "stress.hpp"')
    code = replace_once(code, 'if(argc!=12)', 'if(argc!=14)')
    code = replace_once(code, 'PoleCollisions collisions(particles.size(),density,seed,false);',
                         'VectorCollisions collisions(particles.size(),density,seed,std::stoi(argv[12])==1,argv[13],std::stoi(argv[12])==2);')
    code = replace_once(code, 'auto record=[&]', 'std::ofstream stress(std::string(argv[10])+".stress",std::ios::binary);\n    auto record=[&]')
    code = replace_once(code, 'double a2=a*a;', 'write_stress(stress,t,a,particles,n);\n        double a2=a*a;')
    src = folder / "solver.cpp"
    src.write_text(prefix + code)
    binary = folder / "solver"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-I", str(HERE),
                    str(src), "-o", str(binary)], check=True)
    return binary


def simulate(opts):
    axial = opts.research / "HDBLAST_AXIAL_CURRENT_20261121"
    pol = opts.research / "HDBLAST_POLARIZATION_20261121"
    scatter = opts.research / "HDBLAST_SCATTERING_20261121"
    parent = runpy.run_path(str(axial / "live/evolve.py"))
    orbits = runpy.run_path(str(pol / "orbits/pairs.py"))
    kinetics = runpy.run_path(str(scatter / "kinetic/scatter.py"))
    with np.load(opts.history) as data:
        h = dict(data)
    if not (h["t"][0] < opts.end <= h["t"][-1]):
        raise ValueError("Time outside the inherited driving pulse")
    table = parent["field_table"](h, opts.end, opts.steps, None)
    mark = {"time": opts.end, **{k: float(np.interp(opts.end, h["t"], h[k]))
                                 for k in ("D","a","theta","R","X","B")}}
    birth_seed = orbits["SCRAMBLE"] + {11:19, 12:1, 13:71, 14:121}.get(opts.power,opts.power)
    tags = orbits["seeds"](h,mark,opts.power,birth_seed)
    tags[:,1] = np.interp(tags[:,0],h["t"],h["a"])
    density = float(h["action"])/(6.*float(h["daughter_mass_L"])**3)
    dest = opts.output
    dest.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        binary = opts.binary or build(opts.research,work)
        table.tofile(work/"fields")
        tags.tofile(work/"births")
        subprocess.run([str(binary), str(work/"fields"), str(work/"births"), str(mark["D"]), "2",
                        str(max(1,opts.steps//128)), str(density), str(opts.seed), str(work/"counts"),
                        str(work/"particles"), str(work/"fields_trace"), str(work/"ledger"),
                        str({"full":0,"pole":1,"veto":2}[opts.model]), str(dest/"events.bin")], check=True)
        counts = np.loadtxt(work/"counts")
        raw = np.fromfile(work/"particles",dtype="=f8").reshape(-1,4)
        stress = np.fromfile(work/"fields_trace.stress",dtype="=f8").reshape(-1,10)
        trace = np.fromfile(work/"fields_trace",dtype="=f8").reshape(-1,13)
        budget = [np.fromstring(line,sep=" ") for line in (work/"ledger").read_text().splitlines()]
    if not (np.isfinite(stress).all() and np.isfinite(raw).all() and np.isfinite(trace).all()):
        raise ValueError("Nonfinite result")
    initial, final, inward, outward, source, work = budget[:6]
    gas, injected, expansion, iters, residual = budget[6]
    scale = max(gas, initial.sum(), inward.sum(), 1.)
    field_error = np.max(np.abs(final-initial-inward+outward+source))/scale
    gas_error = abs(gas-injected-expansion-work.sum())/scale
    if max(gas_error,field_error) > 2e-10:
        raise ValueError(("Energy ledger", gas_error, field_error))
    if abs(gas-mark["a"]*mark["D"]*stress[-1,2]/len(raw))>2e-12*gas:
        raise ValueError("Particle/stress energy mismatch")
    snapshots = []
    for t,n,e,peak,xx,yy,zz,xy,xz,yz in stress:
        if not n:
            continue
        pressure = np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])/e
        snapshots.append(dict(time=t, n=int(n), mean_gamma=e/n, gamma_max=peak,
                              Q=zz/e-np.trace(pressure)/3., pressures=np.linalg.eigvalsh(pressure).tolist()))
    p = raw[:,1:]
    theta, u = kinetics["equilibrium"](p)
    axis = np.array([0.,0.,1.])
    target = kinetics["target_cells"](theta,u,axis)
    observed = kinetics["histogram"](p,theta,u,axis)
    # Check that the binary records every accepted collision in the relevant sign class.
    tape = np.fromfile(dest/"events.bin",dtype="=f8").reshape(-1,7)
    if len(tape)!=int(counts[3:6].sum()) or not np.isfinite(tape).all():
        raise ValueError("Incomplete or nonfinite event tape")
    channels = np.bincount(tape[:,1].astype(int), minlength=3)
    if not np.array_equal(channels, counts[3:6]):
        raise ValueError("Channel counts disagree")
    cond = (tape[:,1]==0) & (tape[:,2]>0.97851692957) & (tape[:,2]<0.98650347527)
    def event_summary(selected):
        y=tape[selected]
        return dict(events=len(y),comoving_pair_energy=float(np.sum(y[:,3]*y[:,4])),
                    comoving_shear_change=float(np.sum(y[:,3]*y[:,5])),
                    absolute_comoving_shear_change=float(np.sum(y[:,3]*np.abs(y[:,5]))))
    row = dict(model=opts.model, end=opts.end, pairs=2**opts.power, steps=opts.steps, seed=opts.seed,
               birth_seed=int(birth_seed), birth_tags_sha256=hashlib.sha256(tags.tobytes()).hexdigest(),
               density=density, events_counts=channels.tolist(), proposals=counts[:3].astype(int).tolist(),
               fraction_hit=counts[6], collision_energy_error=counts[7],collision_momentum_error=counts[8],
               max_pair_acceptance=counts[9],max_angle_acceptance=counts[10],field_residual_over_scale=field_error,
               gas_residual_over_scale=gas_error, gas=gas, injected=injected, expansion=expansion,
               init_field=initial.tolist(),final_field=final.tolist(),inward_energy=inward.tolist(),
               outward_energy=outward.tolist(),work_on_gas=work.tolist(),implicit_iterations=int(iters),
               implicit_residual=residual,final_E=trace[-1,1:4].tolist(),final_B=trace[-1,4:7].tolist(),
               Q=snapshots[-1]["Q"],final_pressures=snapshots[-1]["pressures"],tv_to_matched_thermal=float(.5*np.abs(target-observed).sum()),
               common_temperature=float(theta), common_four_velocity=u.tolist(), history=snapshots,
               all_events=event_summary(slice(None)), unlike_events=event_summary(tape[:,1]==0),
               near_pole_band=event_summary(cond),largest_event_sqrt_s_over_M=float(np.max(tape[:,2],initial=0.)),
               sampled_max_gamma_bound=float(2*np.max(stress[:,3])/8300.))
    np.savez(dest/"snapshot.npz",p=p,sign=raw[:,0],stress=stress,trace=trace)
    (dest/"RESULT.json").write_text(json.dumps(row,indent=2,allow_nan=False)+"\n")
    print(opts.model,opts.power,opts.steps,opts.seed,"events",channels,"Q",row["Q"],"pressures",row["final_pressures"],"TV",row["tv_to_matched_thermal"],flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--history",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--binary",type=Path)
    parser.add_argument("--model",choices=("pole","full","veto"),required=True)
    parser.add_argument("--end",type=float,default=7.05)
    parser.add_argument("--power",type=int,default=12)
    parser.add_argument("--steps",type=int,default=2048)
    parser.add_argument("--seed",type=int,default=18431)
    simulate(parser.parse_args())
