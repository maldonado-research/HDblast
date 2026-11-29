"""Compare two energy grids for the same birth tags, proposal ceiling and collision random numbers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import tempfile
from types import SimpleNamespace

HERE=Path(__file__).resolve().parent


def run(opts):
    driver=runpy.run_path(str(HERE/"evolve.py"))
    grid=runpy.run_path(str(HERE/"dress_table.py"))
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        fine=work/"fine.txt"
        grid["build"](fine,4)
        binary=driver["build"](opts.parent,opts.research,work,table_bound=3.3)
        jobs=[(m,s) for m in ("phase","K") for s in (18431,18437)]
        def compare(task):
            model,seed=task
            pair=[]
            for grid_name,table in (("nominal",opts.table),("fine",fine)):
                target=work/f"{model}-{seed}-{grid_name}"
                args=SimpleNamespace(parent=opts.parent,research=opts.research,history=opts.history,
                                     binary=binary,table=table,model=model,end=7.05,power=12,steps=2048,seed=seed,output=target)
                driver["simulate"](args)
                r=json.loads((target/"RESULT.json").read_bytes())
                pair.append(dict(Q=r["Q"],thermal_tv=r["tv_to_matched_thermal"],gas=r["gas"],event_counts=r["events_counts"],
                                 schedule_hash=r["schedule_hash"],birth_tags_hash=r["birth_tags_sha256"]))
            a,b=pair
            if a["schedule_hash"]!=b["schedule_hash"] or a["birth_tags_hash"]!=b["birth_tags_hash"]:
                raise ValueError("Numerical grid changed the comparison's driving randomness")
            return dict(model=model,collision_seed=seed,nominal=a,refined=b,change_in_Q=b["Q"]-a["Q"],
                        change_in_thermal_tv=b["thermal_tv"]-a["thermal_tv"])
        with ThreadPoolExecutor(opts.jobs) as pool:
            results=list(pool.map(compare,jobs))
    return dict(table_refinement=[2,4],common_coefficient_ceiling=3.3,log2_pairs=12,steps=2048,pairs=results)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("parent","research","history","table","output"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--jobs",type=int,default=2)
    args=parser.parse_args()
    args.output.write_text(json.dumps(run(args),indent=2,allow_nan=False)+"\n")
