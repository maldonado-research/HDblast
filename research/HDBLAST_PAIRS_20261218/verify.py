"""Replay the mobile-pair calculations with one BLAS thread and no file overwrites."""
import csv
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name] = "1"
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import numpy as np
import cubic_verify as alt
import mobile_two
from mixtures import CASES, check

# geometry, hopping, (sites, nodes) for stationary and packet comparisons
CONFIG = {
    "both": ("line", .08, (20,16), (16,14)),
    "cubic_width": ("cubic", .08/3, (24,18), (16,14)),
    "line_wide": ("line", .24, (16,32), (12,28)),
    "cubic_bond": ("cubic", .08, (16,32), (12,28)),
}


def run(work, program, *args):
    subprocess.run([sys.executable,"-I","-B","-u",str(ROOT/program), *args],
                   cwd=work, check=True)


def read(path):
    return np.loadtxt(path, skiprows=1, delimiter=",")


def compare(case, label, x, y, tol):
    delta = np.max(abs(x-y))
    print(case, label, 'max absolute change', delta, flush=True)
    assert x.shape==y.shape and delta < tol


def primary(case, work):
    for k in range(3):
        run(work, "both_packet.py", str(k), case)
    for label in ("single","packet"):
        for suffix in ("","_energy"):
            series = []
            for k in range(3):
                name = f"{case}_{label}{suffix}{k}.csv"
                rows = read(work/name)
                compare(case, name, rows, read(ROOT/name), 3.e-10)
                series.append(rows)
            compare(case, 'last refinement '+label+suffix, series[1], series[2], 5.e-8)


def by_grid(case, geom, J):
    with (ROOT/'cubic_verify.csv').open() as f:
        rows = list(csv.DictReader(f))
    found = {}
    for r in rows:
        if r["geometry"]==geom and float(r["J"])==J:
            key = (r["kind"],int(r["sites"]),int(r["nodes"]))
            found.setdefault(key, {})[float(r["gap"])] = np.array(
                [float(r[c]) for c in 'R00 RA RB RAB T00 TA TB TAB PAB ratio ratio_R ratio_T'.split()])
    return found


def crosscheck(case, full=True):
    geom, J, stationary, packet = CONFIG[case]
    if case=="both":
        high = mobile_two.run(*stationary)
        avg = mobile_two.packet(*packet)
    else:
        refs = by_grid(case, geom, J)
        for (kind,s,n), saved in refs.items():
            if not full and (s,n)!=(packet if kind=="packet" else stationary):
                continue
            rows = (alt.packet if kind=="packet" else alt.run)(s,n,J,geometry=geom)
            compare(case, f"site replay {kind} {s} {n}",
                    np.array([np.r_[rows[g],alt.summary(rows[g])] for g in alt.GAPS]),
                    np.array([saved[g] for g in alt.GAPS]), 3.e-8)
            if kind=="stationary" and (s,n)==stationary:
                high = rows
            if kind=="packet" and (s,n)==packet:
                avg = rows
    for label,rows in [('single',high),('packet',avg)]:
        y = read(ROOT/f"{case}_{label}2.csv")
        compare(case,'site vs spectral '+label,y[:,1:],np.array([rows[g] for g in y[:,0]]),1.e-8)

    energy = alt.run(*packet,J,geometry=geom,kinetics=True)
    table = read(ROOT/f"{case}_single_energy2.csv")
    test = []
    with (ROOT/'cubic_energy.csv').open() as f:
        for row in list(csv.reader(f))[1:]:
            if row[0]!=geom or float(row[3])!=J:
                continue
            gap = float(row[4])
            x = energy[gap]
            p = x[:4]+x[4:8]
            u,v,a,b = x[8:12]+x[12:16]
            means = [u/(p[1]+p[3]),v/(p[2]+p[3]),a/p[3],b/p[3]]
            compare(case,'site energy replay',np.r_[x,means],np.array(row[5:],float),2.e-8)
            drop = (p[1]+p[2]+2*p[3])/8
            test.append([gap,u,v,drop,drop-u-v])
    compare(case,'site vs spectral energy', np.array(test),table,1.e-8)


def main():
    cases = sys.argv[1:] or [*CASES, "bounds"]
    with TemporaryDirectory() as work:
        for case in cases:
            if case=="bounds":
                for script in ("mobile_bounds","opening","ground","sharp","cubic","cubic_edge","check","contacts"):
                    run(work,script+".py")
                check()
            elif case in CASES:
                primary(case, Path(work))
                crosscheck(case)
            else:
                raise SystemExit("Choose both, cubic_width, line_wide, cubic_bond or bounds")


if __name__ == '__main__':
    main()
