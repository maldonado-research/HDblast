"""Build and test the diagonal-ensemble calculation using two grids."""
import csv
from math import isclose
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parent
PREV = ROOT.parent / "HDBLAST_CROSSING_20261215"
LABELS = ("case", "stretch", "drag", "q0")
COLS = ("cycle", "time", "a", "speed", "V", "gas_fraction", "visible_fraction",
        "delta_flash", "K_next", "seed", "remaining")


def check(valid, name):
    if not valid:
        raise ValueError(name)


def rows(path):
    with path.open() as file:
        return list(csv.DictReader(file))


def solve(exe, jobs, n, cutoff, steps):
    nodes, weights = np.polynomial.legendre.leggauss(n)
    grid = (nodes+1)*(cutoff/2)
    data = [f"{n} {steps}"]
    data.extend(f"{p} {w}" for p, w in zip(grid, weights*grid**2*(cutoff/2)))
    for idx, (r, rate) in enumerate(jobs):
        data.append(f"{idx} {r['mass_GeV']} {r['U_star']} {r['hidden']} {rate}")
    run = subprocess.run([exe], input="\n".join(data)+"\n", text=True, capture_output=True)
    print(n, cutoff, steps, run.stderr.strip(), flush=True)
    run.check_returncode()
    output = np.array([list(map(float, s.split())) for s in run.stdout.splitlines()])
    check(output.shape == (7680,len(COLS)+1) and np.isfinite(output).all(), "solver shape")
    check(np.array_equal(output[:,0], np.arange(len(jobs)).repeat(64)), "cases")
    check(np.array_equal(output[:,1], np.tile(np.arange(1,65),len(jobs))), "counts")
    return output[:,1:]


def main(write):
    cases = [r for r in rows(PREV/"crossings.csv") if float(r["drag"])==.30]
    jobs = [(r, lam) for r in cases for lam in (0.,.0001,.01)]
    check(len(jobs)==120,"jobs")
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp)/"cycles")
        subprocess.run(["g++","-std=c++17","-O3","-fno-math-errno","-Wall","-Wextra",
                        str(ROOT/"cycles.cpp"),"-o",exe],check=True)
        coarse = solve(exe,jobs,96,12.,96)
        fine = solve(exe,jobs,160,16.,192)
    gap = np.max(np.abs(fine-coarse)/np.maximum(abs(fine),1.e-14),axis=0)
    print("Refinement", dict(zip(COLS, gap.tolist())))
    check(max(gap)<1.e-4, "grid sensitivity")
    records = []
    for i,values in enumerate(fine):
        r, rate = jobs[i//64]
        result = {k:r[k] for k in LABELS} | dict(lam=rate)
        result.update(zip(COLS, values, strict=True))
        result["cycle"] = int(result["cycle"])
        check((rate==0)==(result["visible_fraction"]==0), "radiation")
        check(result["gas_fraction"]>0 and result["seed"]>0, "positivity")
        records.append(result)
    # Locate the first eligible zero without interpolating the chart samples.
    milestones = []
    for i,(star,rate) in enumerate(jobs):
        track = records[64*i:64*(i+1)]
        j = next(k for k,r in enumerate(track) if r["delta_flash"] <= .1)
        lo,hi = track[j-1],track[j]
        check(lo["delta_flash"]>.1 and 16<=j<32,"first eligibility")
        milestones.append({k:star[k] for k in LABELS} | dict(lam=rate, zero=hi["cycle"]+1,
                          before=lo["delta_flash"], at=hi["delta_flash"],
                          a=hi["a"], time=hi["time"], visible_fraction=hi["visible_fraction"],
                          gas_fraction=hi["gas_fraction"], K=hi["K_next"]))
    records = [r for r in records if r["cycle"] in (1,2,4,8,16,32,64)]
    compare("cycles.csv",records,write)
    compare("eligible.csv",milestones,write)


def compare(name, records, write):
    path = ROOT/name
    if write:
        with path.open("w",newline="") as file:
            writer = csv.DictWriter(file,fieldnames=list(records[0]),lineterminator="\n")
            writer.writeheader()
            for r in records:
                writer.writerow({k:v if isinstance(v,str) else format(v,".14g")
                                 for k,v in r.items()})
    for r,saved in zip(records,rows(path),strict=True):
        check(list(r)==list(saved),"schema")
        for k,v in r.items():
            check(saved[k]==v if isinstance(v,str) else
                  isclose(float(saved[k]),v,rel_tol=2e-9,abs_tol=1e-17),k)
    print('Verified',name,len(records))


if __name__ == "__main__":
    main("--write" in sys.argv)
