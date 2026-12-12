"""Run one spreading-source replay, comparing fresh outputs and testing signs."""
import argparse
import json
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
driver = runpy.run_path(str(HERE/"spread.py"))
calc = runpy.run_path(str(HERE/"analyze.py"))
helpers = runpy.run_path(str(driver["LOCAL"]/"verify.py"))
check, compare = helpers["require"], helpers["compare"]


def history(n, p, sign):
    expected = json.loads((HERE/f"spread-{n}.json").read_text())
    old, = [x for x in expected["histories"] if (x["p"], x["sign"]) == (p, sign)]
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"replay.npz"
        driver["calculate"](n, p, sign, path)
        new = calc["summarize"](path, calc["spectrum"]())
    compare(new, old, "radial", 1e-4, 2e-6)
    compare(new["residuals"], old["residuals"], "residuals", 1e-3, 5e-11)
    if n == 8192:
        z = new["residuals"]
        check(z["jump"] < 2e-7 and z["wall"] < 1e-7 and z["rate_error"] < 3e-10, z)
    for key, items in new["samples"].items():
        check(len(items) == 47, key)
        for r in items:
            check(r["scaled_rate"][-1] < 0, r)
            check(r["status"] == ("pass" if sign == 1 else "fail"), r)
        if key == "all":
            falling = [r["radius_microrad"] for r in items if r["max_growth"] < 0]
            check(falling == list(range(1000 if sign == 1 else 1090, 1461, 10)), falling)
            positive = [r["radius_microrad"] for r in items if r["scaled_rate"][1] > 0]
            check(positive == ([] if sign == 1 else list(range(1000, 1090, 10))), positive)
        both = expected["combined"][key][str(p)]
        check(both == dict(passed=[], failed=list(range(1000, 1461, 10)), unresolved=[]), key)


def rays():
    mod = runpy.run_path(str(HERE/"null_check.py"))
    mod["verify_inputs"]()
    new = mod["calculate"]()
    old = json.loads((HERE/"null.json").read_text())
    compare(new, old, "null", 1e-4, 1e-19)
    for case in mod["compare_radial"](HERE/"spread-2048.json", new):
        check(case["same_sign"] and case["max_absolute_difference"] < 1.5e-17, case)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("job", choices=["null", "2048", "4096", "8192"])
    ap.add_argument("p", nargs="?", type=int, choices=(0, 1))
    ap.add_argument("sign", nargs="?", type=int, choices=(-1, 1))
    args = ap.parse_args()
    if args.job == "null":
        rays()
    elif args.sign is None:
        ap.error("provide steps, p and sign")
    else:
        history(int(args.job), args.p, args.sign)
    print("Verified", args.job, args.p, args.sign)
