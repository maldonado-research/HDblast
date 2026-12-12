"""Recompute the reported runs and compare the two propagation methods."""
import argparse
import json
from math import isfinite
from pathlib import Path
import runpy
import sys
from subprocess import run

HERE = Path(__file__).resolve().parent
RAYS = HERE/"rays"
NEG, POS = -1.134765625, 1.8154296875


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def compare(value, old, path):
    require(type(value) is type(old), path)
    if isinstance(old, dict):
        require(value.keys() == old.keys(), path)
        for k in old:
            compare(value[k], old[k], path+"/"+k)
    elif isinstance(old, list):
        require(len(value)==len(old),path)
        for i, item in enumerate(old):
            compare(value[i],item,path+f"/{i}")
    elif path.endswith("/iterations"):
        # The adaptive ray solve can converge a step earlier on another CPU.
        # Check its cap here and all stopping residuals in verify().
        require(2 <= value <= 15, path)
    elif isinstance(old,float):
        # Iteration and constraint residuals are less stable than the waveform.
        tol = 1e-7 if "/max_error/" in path or path.endswith("/radial_error") else 2e-10
        if path.endswith(("/turn","/elapsed","/advanced","/turn_clock_lower")):
            tol = 2e-7
        require(isfinite(value) and isfinite(old) and abs(value-old) <= tol+2e-7*abs(old), f"{path}: {value} vs {old}")
    else:
        require(value == old,path)


def key(row):
    return row["f"], row["eta"], row["tail"]["taper"]


def verify(root):
    premise = runpy.run_path(str(RAYS/"check.py"))["verify_tail"]
    runpy.run_path(str(HERE/"weights.py"))["certify"]()
    data = {}
    for n in (2048,4096,8192):
        path = f"{n}.json"
        records = json.loads((root/path).read_bytes())
        compare(records,json.loads((HERE/path).read_bytes()),path)
        required = {(f,eta,0.) for f in (0.,1.,NEG,POS) for eta in (0,1,-1)}
        for f in (NEG,POS):
            for taper in (.1,.2,.4):
                if n!=8192 or (f==NEG and taper==.2):
                    required.update((f,eta,taper) for eta in (-1,1))
        data[n] = {key(row):row for row in records}
        require(len(records)==len(required) and data[n].keys()==required,"Outgoing coverage")
        for (f,eta,t),row in data[n].items():
            tail = row["tail"]
            err = tail["max_error"]
            require(tail["steps"]==n and tail["min_gap"]>0 and tail["max_H"]<0,"Launch")
            require(max(err.values()) < (9e-5 if n==2048 else 9e-6), "Mass or junction")
            require(max(err["proper"],err["shape"])<(6e-7 if n==2048 else 6e-8),"Energy identity")
            if eta and f in (NEG,POS):
                premise(row)
            turned = f in (0.,1.) or (f==NEG and eta==-1)
            require(row["after"]["status"]==("turned" if turned else "fell_back"),"Event")
            if t:
                require(tail["final_power"]==0.,"Taper")
            if n==8192 and f==NEG and eta==-1 and not t:
                cont = row["continuation"]
                require(.04157<cont["gross_fraction"]<.04159,"Gross cost")
                require(.01449<cont["weighted_fraction"]<.01452,"Weighted cost")
        winner, other = [data[n][NEG,sign,.2]["tail"] for sign in (-1,1)]
        require(other["W"]-winner["W"]>.0008, "Incident order")
        require(winner["W"]-winner["returned"]>other["W"]-other["returned"]+.004, "Net order")
    for low,high in ((2048,4096),(4096,8192)):
        for k,row in data[high].items():
            first,last = data[low][k]["after"],row["after"]
            for name,limit in (("W",7e-6),("returned",7e-6),("turn",6e-5),("shortfall",5e-9)):
                if name in last:
                    require(abs(first[name]-last[name])<limit,"Refinement "+name)
    path = "rays/results.json"
    records = json.loads((root/path).read_bytes())
    compare(records,json.loads((HERE/path).read_bytes()),path)
    expected = {(f,sign,t) for f,t in ((NEG,0.),(POS,0.),(NEG,.2)) for sign in (-1,1)}
    require(len(records)==12,"Ray count")
    for n in (448,672):
        subset = {key(r): r for r in records if r["tail"]["steps"]==n}
        require(subset.keys()==expected,"Ray coverage")
        for k,r in subset.items():
            premise(r)
            z = r["tail"]
            require(max(z["max_error"].values())<(5e-5 if n==448 else 1e-5),"Ray residuals")
            residuals = z["max_error"]
            require(0 <= residuals["amp_err"] < 1e-7 and
                    0 <= residuals["fixed_point"] < 1e-8 and
                    0 <= residuals["last_step"] < 1e-8, "Ray convergence")
            ref = data[8192][k]["tail"]
            for field,limit in (("phi",3e-10),("u",7e-8),("W",3e-7),("returned",3e-7),("mu",5e-6)):
                require(abs(ref[field]-z[field]) < limit,"Cross-method "+field)
    print("Coherent return, passive controls, gate tests and two-solver comparison passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--output-dir",type=Path,help="rebuild in a new directory")
    group.add_argument("--saved",action="store_true",help="only check the distributed tables")
    args = parser.parse_args()
    root = HERE if args.saved else args.output_dir.resolve()
    if not args.saved:
        root.mkdir()
        (root/"rays").mkdir()
        python = [sys.executable,"-I","-B"]
        for steps in ("2048","4096","8192"):
            run(python+[HERE/"check.py","--steps",steps,"--output",root/(steps+".json")],check=True)
        run(python+[RAYS/"check.py","--research",HERE.parent,"--output",root/"rays/results.json"],check=True)
    verify(root)
