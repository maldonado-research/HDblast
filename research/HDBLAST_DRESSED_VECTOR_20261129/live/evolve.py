"""Live shell evolutions with a shared proposal clock for two J=1 dressings and the Born control."""
import argparse
import hashlib
import json
from pathlib import Path
import runpy
import shlex
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

HERE=Path(__file__).resolve().parent
MODELS={"born":0,"phase":1,"K":2}


def build(parent,research,work,table_bound=None):
    api=runpy.run_path(str(parent/"evolve.py"))
    change=api["replace_once"]
    # Source assembly inherits all field/current/birth evolution and the tested t/u scattering law.
    api["build"](research,work)
    src=work/"solver.cpp"
    code=change(src.read_text(),'if(argc!=14)','if(argc!=16)')
    code=change(code,'std::stoi(argv[12])==1,argv[13],std::stoi(argv[12])==2',
                'std::stoi(argv[14]),argv[13],argv[15]')
    src.write_text(code)
    header=(parent/"collide.hpp").read_text()
    header=change(header,'#include "angular.hpp"','#include "envelope.hpp"')
    header=change(header,'std::mt19937_64 rng;', '''std::mt19937_64 rng;
    hd29_dressed::Table table;
    dressed_collision::Law law;
    uint64_t local_state=0, schedule_hash=14695981039346656037ULL;
    const std::string tape_name;
    double largest_all_pair_ceiling=0.;

    // Independent small substream per proposal. A rejected collision cannot shift the future
    // Poisson clock, pair choices or random draws available to subsequent proposals.
    double local_uniform() {
        uint64_t z=(local_state+=0x9e3779b97f4a7c15ULL);
        z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;
        z=(z^(z>>27))*0x94d049bb133111ebULL;
        z^=z>>31;
        return (static_cast<double>(z>>12)+.5)*0x1p-52;
    }''')
    header=change(header,'const bool pole_only, omit_band;', '')
    header=change(header,'bool isolated,const char* tape_file,bool remove_band=false):',
                  'int model,const char* tape_file,const char* table_path):')
    header=change(header,'rng(seed),contacts(count,0),density(factor),unlike_limit(vector_collision::global_envelope(false,isolated)),',
                  'rng(seed),table(table_path),law(table,model),tape_name(tape_file),contacts(count,0),density(factor),unlike_limit(law.unlike_limit),')
    header=change(header,'like_limit(vector_collision::global_envelope(true,isolated)),pole_only(isolated),omit_band(remove_band),',
                  'like_limit(vector_collision::global_envelope(true,false)),')
    header=change(header,'if (!pole_only && uniform()*limit>=unlike_limit)', 'if (uniform()*limit>=unlike_limit)')
    header=change(header,'const size_t N=n/2;','''const size_t N=n/2;
        // The bound holds for every possible pair entering the collision substep.
        double max_energy=0.;
        for(size_t k=0;k<n;++k) max_energy=std::max(max_energy,energy(a,p[k].u)/a);
        largest_all_pair_ceiling=std::max(largest_all_pair_ceiling,2.*max_energy/vector_collision::M);
        if(largest_all_pair_ceiling>table.max_x()) throw std::runtime_error("Pulse exceeds table energy domain");''')
    header=change(header,'const double en=energy(1.,next), eo=energy(1.,other);','''const double en=energy(1.,next), eo=energy(1.,other);
        // An accepted collision can change the largest individual energy within a substep.
        largest_all_pair_ceiling=std::max(largest_all_pair_ceiling,2.*std::max(en,eo)/vector_collision::M);
        if(largest_all_pair_ceiling>table.max_x()) throw std::runtime_error("Collision exceeds table energy domain");''')
    header=change(header,'++attempts[channel];','''++attempts[channel];
            local_state=rng();
            schedule_hash=(schedule_hash^local_state)*1099511628211ULL;
            schedule_hash=(schedule_hash^ip)*1099511628211ULL;
            schedule_hash=(schedule_hash^iq)*1099511628211ULL;''')
    header=change(header,'angular.local_envelope(like,pole_only)', 'law.local_envelope(angular,like)')
    header=change(header,'if (uniform()>=ratio)', 'if (local_uniform()>=ratio)')
    header=change(header,'angular.sample_envelope(like,pole_only,[this](){return uniform();})',
                  'law.sample_envelope(angular,like,[this](){return local_uniform();})')
    header=change(header,'angular.kernel(mu,like,pole_only)/angular.angular_envelope(mu,like,pole_only)',
                  'law.kernel(angular,mu,like)/law.angular_envelope(angular,mu,like)')
    header=change(header,'if (uniform()>=aratio)', 'if (local_uniform()>=aratio)')
    header=change(header,'vector_collision::pi*uniform()', 'vector_collision::pi*local_uniform()')
    header=change(header,'// Artificial sensitivity run. Consume the same angle and azimuth even for a zeroed encounter.\n        if (omit_band && channel==0 && row[2]>0.97851692957 && row[2]<0.98650347527) return;', '')
    header=change(header,'tape.flush();','''tape.flush();
        std::ofstream schedule(tape_name+".schedule");
        schedule<<std::hex<<schedule_hash<<" "<<std::setprecision(17)<<largest_all_pair_ceiling<<"\\n";
        if(!schedule) throw std::runtime_error("Missing proposal-clock digest");''')
    (work/"collide.hpp").write_text(header)
    for name in ("angular.hpp","stress.hpp"):
        shutil.copyfile(parent/name,work/name)
    # Quote includes resolve against the directory containing their header.
    for name in ("envelope.hpp","dressed.hpp"):
        shutil.copyfile(HERE/name,work/name)
    binary=work/"dressed"
    flags=[] if table_bound is None else [f"-DHDBLAST_PAIRED_TABLE_BOUND={float(table_bound):.17g}"]
    subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off",*flags,"-I",str(work),str(src),"-o",str(binary)],check=True)
    return binary


def simulate(opts):
    parent=opts.parent.resolve()
    api=runpy.run_path(str(parent/"evolve.py"))
    with tempfile.TemporaryDirectory() as folder:
        work=Path(folder)
        binary=opts.binary.resolve() if opts.binary else build(parent,opts.research,work)
        run=work/"run-model"
        run.write_text("#!/bin/sh\nexec "+shlex.quote(str(binary))+
                       ' "$@" '+str(MODELS[opts.model])+" "+shlex.quote(str(opts.table.resolve()))+"\n")
        run.chmod(0o755)
        arg=SimpleNamespace(**vars(opts))
        arg.model="full"
        arg.binary=run
        api["simulate"](arg)
    out=opts.output/"RESULT.json"
    row=json.loads(out.read_bytes())
    row["model"]=opts.model
    digest,ceiling=(opts.output/"events.bin.schedule").read_text().split()
    row["schedule_hash"]=digest
    row["all_possible_collision_pair_ceiling_sqrt_s_over_M"]=float(ceiling)
    row["coefficient_table_sha256"]=hashlib.sha256(opts.table.read_bytes()).hexdigest()
    out.write_text(json.dumps(row,indent=2,allow_nan=False)+"\n")
    print(opts.model,opts.power,opts.steps,opts.seed,row["schedule_hash"],row["Q"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent",type=Path,required=True,help="Live subdirectory of the preceding narrow-vector study")
    for k in ("research","history","table","output"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--binary",type=Path)
    p.add_argument("--model",choices=MODELS,required=True)
    p.add_argument("--end",type=float,default=7.05)
    p.add_argument("--power",type=int,default=12)
    p.add_argument("--steps",type=int,default=2048)
    p.add_argument("--seed",type=int,default=18431)
    simulate(p.parse_args())
