"""Compile the source-clock search and compare refinements, brackets and data."""
import csv
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

here = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Enable assertions")


def rows(lines):
    return [{k:float(v) if v else None for k,v in r.items()} for r in csv.DictReader(lines)]


def main():
    table = rows((here/'cases.csv').read_text().splitlines())
    fields = ("P","turn","turn_u","opening_fraction","cap_age","flux_ratio",
              "density_ratio","yield_ratio")
    worst = 0.
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/"window"
        subprocess.run(["g++","-std=c++17","-O3","-Wall","-Wextra","-Werror",
                        here/"window.cpp","-o",exe],check=True)

        def compute(n,tol,*args):
            output = subprocess.check_output([exe,str(n),str(tol),*args],text=True)
            return rows(output.splitlines())

        for n in (256,512):
            for a,b in zip(table,compute(n,1e-8),strict=True):
                assert a["P"] == b["P"]
                assert 2.2377 < b["turn"] < 3.671418026706 < b["cap_age"] < 4.671418026706
                assert 0 < b["opening_fraction"] < 1
                assert 0 < b["density_ratio"] < b["yield_ratio"] < 1 < b["flux_ratio"]
                assert -1e-11 < b["upper_ratio"]-b["flux_ratio"] < 1.001e-8
                if b["P"] >= .85:
                    assert b["floor_age"] < b["turn"] and b["turn_fraction"] < 1e-12
                else:
                    assert b["floor_age"] is None and b["turn_fraction"] > 0
                for key in a:
                    if key == "splits":
                        continue
                    if a[key] is None:
                        assert b[key] is None
                        continue
                    diff = abs(a[key]-b[key])
                    assert diff < (1e-10 if key=="flux_ratio" else 2e-6), (key,a,b)
                worst = max(worst,abs(a["flux_ratio"]-b["flux_ratio"]))
        print("Maximum change in mean flux ratio",worst)
        lo = compute(512,1e-9,"1.2203932")[0]["upper_ratio"]
        hi = compute(512,1e-9,"1.2203934")[0]["flux_ratio"]
        target = 1.0568242627433
        print("Numerical check for P from 1.2203932 to 1.2203934",lo,target,hi)
        assert lo < target < hi
        assert abs(next(a["flux_ratio"] for a in table if a["P"]==1.22039335213)-target)<1e-10

    if "--independent" in sys.argv:
        result = runpy.run_path(str(here/"independent.py"))["survey"](.0625)
        matched = 0
        for i in range(1,len(result),8):
            values = dict(zip(fields,result[i:i+8],strict=True))
            if values["P"]==result[0]:
                continue
            candidate = min(table,key=lambda a:abs(values["P"]-a["P"]))
            for key in fields:
                tol = 1e-10 if key in ("flux_ratio","P") else 2e-6
                assert abs(values[key]-candidate[key]) < tol, (key,values,candidate)
            matched += 1
        assert matched == 7
        print("Independent receiver-clock solutions matched",matched)


if __name__ == "__main__":
    main()
