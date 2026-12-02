"""Recover the three radial Maxwell modes, outer clock and original collar from the parent integrator."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory

import numpy as np


def build(research, scratch):
    polar = research / "HDBLAST_POLARIZATION_20261121"
    builder = runpy.run_path(str(research / "HDBLAST_AXIAL_CURRENT_20261121/fields/extract.py"))["build"]
    prior, exe = builder(polar, scratch)
    path = scratch / "probe.cpp"
    code = path.read_text()

    def insert(old, new):
        nonlocal code
        if code.count(old) != 1:
            raise ValueError(("Parent recorder anchor changed", old))
        code = code.replace(old, new)

    insert("struct Solver {", """static bool saving=false;
static std::ofstream geometry;
struct Solver {""")
    insert("            probe_cell(y,dy,cell,geom,emitted,w.k);", """
            if(saving) for(const Geo &z:geom){
                const double v[]={z.r,z.rx,z.u,z.n,z.nx};
                geometry.write(reinterpret_cast<const char*>(v),sizeof(v));
            }
            probe_cell(y,dy,cell,geom,emitted,w.k);""")
    insert("double last_probe_print=-1.;", """double last_probe_print=-1., birth_tau=-1.,previous_geo=-1.;
    bool started=false;
    std::ifstream input(std::string(argv[35])+".tau");
    if(!(input>>birth_tau)) throw std::runtime_error("Missing birth time");
    const std::string record_prefix=argv[35];
    geometry.open(record_prefix+".geometry",std::ios::binary);
    geometry.exceptions(std::ios::badbit|std::ios::failbit);""")
    anchor = "        s.rhs(y, dy, check ? &z : nullptr);"
    insert(anchor, """
        if(!started && std::abs(t-birth_tau)<2e-12){
            std::ofstream out_state(record_prefix+".state",std::ios::binary);
            out_state.exceptions(std::ios::badbit|std::ios::failbit);
            for(int j=0;j<P*cells;++j){
                for(int m=0;m<3;++m) for(int var=0;var<3;++var){
                    const int col=m==2 ? var : 3+m+probe_count*var;
                    const double v=y[s.index(j,col)];
                    out_state.write(reinterpret_cast<const char*>(&v),sizeof(v));
                }
            }
            started=true;
        }
        saving=started && (t-previous_geo>=.00012 || t+2.*dt0>=end);
        if(saving){
            const auto wall_state=wall(y,y[s.index(0,I)]);
            const double record[]={t,y[SU],y[A_W],y[H],wall_state.e,wall_state.p};
            geometry.write(reinterpret_cast<const char*>(record),sizeof(record));
            previous_geo=t;
        }
""" + anchor + "\n        saving=false;")
    # Binary wall histories have already been reproduced by the parent study.
    insert("if(t<.020 || t>6.18 || t-last_probe_print>=.0004)", "if(false)")
    path.write_text(code)
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off","-I",str(prior/"boost"), str(path),"-o",str(exe)],check=True)
    return prior, exe


def generate(research, output_dir, jobs):
    polar=research/"HDBLAST_POLARIZATION_20261121"
    parent=research/"HDBLAST_POSTBIRTH_LAUNCH_20261202/parent"
    prior_data=json.loads((parent/"results.json").read_text())
    solve=runpy.run_path(str(parent/"extract.py"))["solve"]
    channels=json.loads((polar/"fields/FIELDS.json").read_text())["dedicated_half"]["channels"]
    meta=json.loads((polar/"parent/parent/history/markers.json").read_text())
    output_dir.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix="hdblast-initial-waves-") as temp:
        folder=Path(temp)
        prior,exe=build(research,folder)
        settings=json.loads((prior/"prior/envelope/ENVELOPE.json").read_text())["parameters"]["mass_4e12"]
        def one(item):
            name,r=item
            dest=folder/(name+".bin")
            start=r["birth_left"]
            Path(str(dest)+".tau").write_text(repr(start))
            amp=r["amplitude"]
            solve(amp,r["mesh_multiplier"],prior,exe,meta,folder,r["buffered_end"])
            cells=r["mesh_multiplier"]*settings["late_cells"]
            state=np.fromfile(str(dest)+".state").reshape(cells,4,3,3)
            raw=np.fromfile(str(dest)+".geometry").reshape(-1,6+cells*20)
            sample=raw[:,:6]
            geo=raw[:,6:].reshape(-1,cells,4,5)
            scales=np.array([.04/np.sqrt(2)*channels["2_early"]["flux_normalizing_multiplier"],
                             .04/np.sqrt(2)*amp*channels["2_late_birth"]["flux_normalizing_multiplier"],1.])
            state*=scales[None,None,:,None]
            if (abs(sample[0,0]-start)>2e-12 or sample[-1,0]<start+prior_data["matched_age"] or
                not np.all(np.diff(sample[:,0])>0) or not np.all(geo[:,:,:,3]>0)):
                raise ValueError(("Missing original collar or incomplete clock",name))
            # The parent early/profile pulses have compact support in tube proper time.
            # Only the inherited late_birth profile can overlap any post-formation interval.
            if sample[0,1]<.02: raise ValueError("Cannot omit the original early source")
            with NamedTemporaryFile(dir=output_dir,suffix=".npz",delete=False) as staging:
                temp_state=Path(staging.name)
            try:
                np.savez_compressed(temp_state,state=state,depth=settings["depth"],
                                    tube_start=sample[0,1],source_scale=scales[1],scales=scales,
                                    t=sample[:,0],tube_time=sample[:,1],a=sample[:,2],H=sample[:,3],
                                    e=sample[:,4],p=sample[:,5],geo=geo)
                temp_state.replace(output_dir/(name+".npz"))
            finally:
                temp_state.unlink(missing_ok=True)
            print("Recorded waves and collar",name,flush=True)
        with ThreadPoolExecutor(jobs) as pool:
            list(pool.map(one, sorted(prior_data["runs"].items(), key=lambda item:item[1]["mesh_multiplier"])))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,required=True)
    parser.add_argument("--output-dir",type=Path,required=True)
    parser.add_argument("--jobs",type=int,default=2)
    args=parser.parse_args()
    generate(args.research.resolve(),args.output_dir.resolve(),args.jobs)
