"""Check the saved records and independently regenerate selected calculations."""
import argparse
import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


ROOT = Path(__file__).resolve().parent


def require(test, message):
    if not test:
        raise AssertionError(message)


def saved(name):
    return json.loads((ROOT/f"{name}.json").read_text())


def run(name):
    output = subprocess.check_output([sys.executable, "-I", "-B", ROOT/f"{name}.py"])
    return json.loads(output)


def compare(new, old, label, rtol=2e-5, atol=1e-9):
    if isinstance(old, dict):
        require(set(new) == set(old), label)
        for key in old:
            compare(new[key], old[key], label+"/"+key, rtol, atol)
    elif isinstance(old, (tuple, list)):
        for i, (x, y) in enumerate(zip(new, old, strict=True)):
            compare(x, y, f"{label}/{i}", rtol, atol)
    elif isinstance(old, float):
        require(np.isfinite(new) and abs(new-old) <= atol+rtol*abs(old),
                (label, new, old))
    else:
        require(new == old, label)


def claims(r):
    fixed = r["sign"] == -1
    require(len(r["late"]["cases"]) == 53, "profile count")
    for x in r["late"]["cases"]:
        lo, hi = x["min_growth"], x["max_growth"]
        require(0 < lo <= hi if fixed else lo <= hi < 0, x)
        if r["steps"] != 8192:
            a, b = x["disjoint_min"], x["disjoint_max"]
            require(0 < a <= b if fixed else a <= b < 0, x)
    for m in r["mixtures"].values():
        require(m["min_aligned"] > 0 and m["min_difference"] > 0, m)
    small, large = [r["early"]["cases"][i] for i in (0, 46)]
    require(large["max_growth"] < 0, large)
    require(small["max_growth"] < 0 if fixed else small["min_growth"] > 0, small)
    if r["steps"] >= 4096:
        h = r["last_cut_checks" if r["steps"] == 8192 else "last_cut_through_49152"]
        require(h["jump"] < 2e-7 and h["wall"] < 1e-7 and h["rate_error"] < 3e-10, h)


def analytical():
    for name in ("certificate", "budget"):
        require(run(name) == saved(name), name)
    compare(run("weights"), saved("weights"), "weights", 1e-6, 1e-13)
    mesh = run("fem")
    compare(mesh, saved("fem"), "fem", 1e-6, 1e-15)
    ans = (4*mesh[-1]["largest"]-mesh[-2]["largest"])/3
    require(abs(ans-9.45118e-6) < 1e-11, ans)
    compare(run("sampling"), saved("sampling"), "sampling", 2e-8, 1e-10)
    for steps in (2048, 4096, 8192):
        record = saved(f"response-{steps}")
        require({(r["p"], r["sign"]) for r in record["rows"]} ==
                {(0, -1), (0, 1), (1, -1), (1, 1)}, steps)
        for r in record["rows"]:
            claims(r)


def null():
    data = run("null_check")
    compare(data, saved("null"), "null", 1e-4, 1e-10)
    for x, y in zip(data["rows"], saved("null")["rows"], strict=True):
        for a, b in zip(x["caps"], y["caps"], strict=True):
            for u, v in zip(a["sums"], b["sums"], strict=True):
                for key in ("null_512", "radial_512", "radial_384"):
                    compare(u[key], v[key], key, 1e-4, 1e-19)
            k = a["sums"][-1]
            require(np.all(np.array(k["null_512"])*k["radial_512"] > 0), k)


def check_response(n, p, sign):
    mod = runpy.run_path(str(ROOT/"response.py"))
    coeffs = mod["spectra"](192)
    if n == 8192:
        coeffs = coeffs[1::2]
    weights = mod["quadratures"](coeffs**2)
    old = saved(f"response-{n}")
    compare({k: w.sum(axis=0) for k, w in weights.items()}, old["weight_sums"], "weights")
    expected, = [r for r in old["rows"] if r["p"] == p and r["sign"] == sign]
    with TemporaryDirectory() as temp:
        path = Path(temp)/"wave.npz"
        runpy.run_path(str(ROOT/"propagate.py"))["propagate"](n, p, sign, path)
        row = mod["compute"](path, n, p, sign, weights, coeffs)
    claims(row)
    compare(row, expected, "propagation", 1e-4, 2e-6)
    for key in ("last_cut_checks", "last_cut_through_49152"):
        compare(row[key], expected[key], key, 1e-3, 5e-11)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("job", choices=["math", "null", "2048", "4096", "8192"])
    ap.add_argument("p", nargs="?", choices=[0, 1], type=int)
    ap.add_argument("sign", nargs="?", choices=[-1, 1], type=int)
    args = ap.parse_args()
    if args.job == "math":
        analytical()
    elif args.job == "null":
        null()
    else:
        if args.sign is None:
            ap.error("provide steps, p and sign")
        check_response(int(args.job), args.p, args.sign)
    print("Verified", *sys.argv[1:])
