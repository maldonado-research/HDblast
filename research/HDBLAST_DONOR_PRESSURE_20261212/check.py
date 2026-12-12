"""Apply the stretching-channel equations in a temporary directory and replay."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from scipy.integrate import cumulative_simpson, simpson
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
BASE = "HDBLAST_AUTONOMOUS_SWITCH_20261212"
L = .0015


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def load(base):
    src = base/"switch.py"
    require(digest(src) == "bc5b382857cf93e90d984c0a7ad5418a881808f6b418442e43db779aa5a8ae0e", "Source")
    require(digest(base/"inputs.sha256") == "ab05617b73c5f064d7a945af16e59655be518eee13295c7f2f5c9fac7e1f64b7", "Inputs")
    require(digest(base/"echoes.json") == "b1cb9c006759ada7566c3bd5aa42a4fd4046ddda916b9887bd6d5201e269d717", "Echo data")
    original = runpy.run_path(str(src))
    exp, _ = original["inputs"]()
    with TemporaryDirectory() as temp:
        path = Path(temp)/"stretch.py"
        run(["patch","--batch","--silent","-F","0","-o",path,src,HERE/"stretch.patch"], check=True, cwd=temp)
        require(digest(path) == "8d2adb5fbfff7611f7d7bb871894481b4a5be586888ae24c656a736189781e33", "Variant")
        march = runpy.run_path(str(path))["march"]
    return exp, original["NEG"], march


def observations(r, trace):
    """Reconstruct line time and work from stored radius samples."""
    s, R, heat, Q = trace[:,[0,3,10,19]].T
    p = r["exponent"]
    stretch = (R/R[0])**p
    clock = cumulative_simpson(1/stretch, x=s, initial=0.)
    work = -simpson(heat*CubicSpline(s,np.log(stretch))(s,1), x=s)
    require(abs(clock[-1]-r["end_clock"]) < 5e-10 and abs(work-r["compression"]) < 1e-9, "Work or clock")
    info = dict(compression_check=work, clock_check=clock[-1])
    if r["status"] == "closed":
        earlier = float(CubicSpline(clock,s)(clock[-1]-2*L))
        factor = (float(CubicSpline(s,stretch)(earlier))/stretch[-1])**2
        expected = factor*float(CubicSpline(s,Q)(earlier))
        require(earlier > r["closure"] and abs(expected-r["final_power"]) < 1e-4, "Delayed power")
        info.update(delayed_time=earlier, stretch_factor=factor, delayed_power_check=expected)
    return info


def calculate(base):
    exp, mixture, march = load(base)
    fixed = {(r["steps"], r["reflection"]):r for r in json.loads((base/"echoes.json").read_bytes())}
    rows = []
    for n in (2048,4096,8192):
        for p in (0.,1.):
            for sign in (-1,1):
                r = march(exp.source(mixture), exp.p, exp.port, n, 1, exp.gap, energy=.002, horizon=2.,
                          trace=True, line=True, mirror=(L,sign), exponent=p)
                trace = r.pop("history")
                before = trace[trace[:,0] <= r["front"]]
                if sign == -1:
                    reference = before
                else:
                    require(np.array_equal(before,reference), "Pre-echo disagreement")
                r.update(observations(r,trace))
                old = fixed[n,sign]
                if not p:
                    for name in ("heat","speed","emitted","final_power","W","mu","front"):
                        require(abs(r[name]-old[name]) < 2e-9,"Fixed-length recovery "+name)
                r.update(length=L, mixture=mixture)
                rows.append(r)
                print(n,p,sign,r["status"],r["compression"],r["final_power"],flush=True)
    check(rows)
    return rows


def check(rows):
    keys = [(n,p,s) for n in (2048,4096,8192) for p in (0.,1.) for s in (-1,1)]
    require([(r["steps"],r["exponent"],r["reflection"]) for r in rows] == keys, "Coverage")
    result = dict(zip(keys,rows))
    for (n,p,sign),r in result.items():
        require(r["eta"] == 1 and r["horizon"] == 2 and r["energy"] == .002 and
                r["length"] == L and r["mixture"] == -1.134765625, "Launch")
        require(r["min_load"] >= -1e-11 and r["min_gap"] > 0 and r["max_H"] < 0 and
                min(r["min_rad"],r["min_u"]) >= -1e-10, "Branch")
        require(max(r["max_error"].values()) < 2e-5 and r["radial_error"] < 2e-5 and
                r["line_energy_error"] < {2048:1.5e-7,4096:6e-8,8192:1e-8}[n], "Energy")
        if sign == -1:
            require(r["status"] == "closed" and len(r["reversal_times"]) == 2 and
                    r["wave_residual"] < 2.2e-5 and .011 < r["closure"] < .01103, "Fixed end")
        else:
            require(r["status"] == "open_exit" and len(r["reversal_times"]) == 5 and
                    .0158 < r["open_exit"] < .01582, "Free end")
        if p:
            old = result[n,0.,sign]
            require(3e-6 < r["compression"] < 3.5e-6 and r["front"] < old["front"], "Compression")
            if sign == -1:
                require(1.032 < r["final_power"]/old["final_power"] < 1.033 and
                        1.000004 < r["emitted"]/old["emitted"] < 1.000006, "Power and energy")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research",type=Path,default=HERE.parent)
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    # Compare serialized types, as in the original switch verifier.
    rows = json.loads(json.dumps(calculate(args.research.resolve()/BASE),allow_nan=False))
    if (HERE/"results.json").exists():
        archived = json.loads((HERE/"results.json").read_bytes())
        check(archived)
        runpy.run_path(str(args.research.resolve()/BASE/"verify.py"))["compare"](rows,archived,"results.json")
    with args.output.open("x") as fp:
        fp.write(json.dumps(rows,sort_keys=True,indent=2,allow_nan=False)+"\n")
