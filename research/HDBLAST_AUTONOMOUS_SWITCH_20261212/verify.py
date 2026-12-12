"""Rebuild and check the switch histories, independent ray grids and receiver tests."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from math import isfinite, sqrt
from pathlib import Path
import runpy
from subprocess import run
import sys

HERE = Path(__file__).resolve().parent
NEG, POS = -1.134765625, 1.8154296875
PREDICTIONS = (-1.10, -1.12, -1.15, -1.17)
MESHES = (2048, 4096, 8192)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def compare(new, old, path):
    require(type(new) is type(old), path)
    if isinstance(old, dict):
        require(new.keys() == old.keys(), path)
        for key in old:
            compare(new[key], old[key], path + "/" + key)
    elif isinstance(old, list):
        require(len(new) == len(old), path)
        for i, item in enumerate(old):
            compare(new[i], item, f"{path}/{i}")
    elif path.endswith("/iterations"):
        # The fixed point can converge on another iteration on a different CPU.
        require(2 <= new <= 20, path)
    elif isinstance(old, float):
        tol = 3e-10
        if "/max_error/" in path or path.endswith(("_error", "_shift", "_change", "clock_discrepancy")):
            tol = 1e-7
        if path.endswith(("/turn", "/turn_clock_lower", "_from_closure", "_from_cut", "_after_closure")):
            tol = 2e-7
        require(isfinite(new) and isfinite(old) and abs(new-old) <= tol+2e-7*abs(old),
                f"{path}: {new} vs {old}")
    else:
        require(new == old, path)


def table(root, path):
    data = json.loads((root/path).read_bytes())
    compare(data, json.loads((HERE/path).read_bytes()), path)
    return data


def key(r):
    t = r["tail"]
    return r["f"], r["eta"], t["energy"], t["horizon"]


def primary(root, prefix, n):
    rows = table(root, f"{prefix}{n}.json")
    if prefix:
        expected = [(f, eta, K, h, False) for f, eta, K, h in runpy.run_path(str(HERE/"load.py"))["cases"]()]
    else:
        specs = list(runpy.run_path(str(HERE/"switch.py"))["scenarios"]())
        require([r["group"] for r in rows] == [s[0] for s in specs], "Group labels")
        expected = [s[1:] for s in specs]
    require([key(r)+(r["tail"]["prescribed"],) for r in rows] == expected, "Case list")
    result = {}
    for row in rows:
        t, after = row["tail"], row["after"]
        f, eta, K, horizon = k = key(row)
        err = t["max_error"]
        require(t["eta"] == eta and t["steps"] == n and t["taper"] == 1/3, "Parameters")
        require(t["min_gap"] > 0 and t["max_H"] < 0 and t["min_rad"] >= -1e-11
                and t["min_u"] >= -1e-9 and min(t["min_control"], t["heat"]) >= 0, "Illumination")
        require(max(err.values()) < {2048:1e-4,4096:1.6e-5,8192:2.6e-6}[n]
                and t["radial_error"] < 4e-5, "Mass and junction")
        require(max(err[z] for z in ("proper","modes","energy")) < {2048:7e-7,4096:6e-8,8192:6e-9}[n]
                and err["controller"] < 3e-9 and err["area"] < (4e-8 if prefix else 4e-10), "Work")
        require(abs(t["start"]-2*t["target"]/3) < 1e-9, "Entry time")
        status = t["status"]
        if status == "closed":
            require(t["closure"] is not None and t["speed"] > 0 and t["open_exit"] is None
                    and t["final_power"] < 1e-18 and t["coast"] >= 0, "Closure")
            expected_turn = f in (0., 1.) or (eta < 0 and f <= -1.1)
            require(after["status"] == ("turned" if expected_turn else "fell_back"), "Receiver")
            if expected_turn:
                require(0 < after["crest"] < after["turn"] < 25 and after["H25"] > 0, "Turn")
            else:
                require(0 < after["reversal"] < .09, "Reversal")
        else:
            require(t["closure"] is None and after["status"] == "no_postpulse_test", "Still driven")
            if status == "open_exit":
                require(t["speed"] < 0 and t["position"] < t["start"] and t["open_exit"] is not None,
                        "Exit")
            else:
                require(status == "pending" and k == (NEG,1,.003,1.25), "Unresolved")
        if t["prescribed"]:
            require(t["speed"] == 1 and abs(t["closure"]-t["target"]) < 1e-12, "Imposed")
            continue
        require(abs(K*(t["speed"]**2-1)-t["control_work"]) < 3e-9, "Controller work")
        if K == .01:
            require(status == "closed" and t["peak_work"]/K < 33/49, "High budget")
            if not prefix:
                require((1+sqrt(1+t["control_work"]/K)-t["speed_bound"])/2 > 4/7, "Speed bound")
        if prefix:
            require(t["impulse"]+1e-8 >= 2*K*abs(1-t["speed"]), "Absolute impulse")
        require(k not in result, "Repeated free switch")
        result[k] = row
    if not prefix:
        for f in PREDICTIONS:
            for eta in (-1,1):
                row = result[f,eta,.001,1.25]
                require(row["group"] == "prediction" and
                        row["tail"]["status"] == ("closed" if eta < 0 else "open_exit"), "Prediction")
    split = result[NEG,1,.002,1.75]["tail"]
    require(len(split["reversal_times"]) == (2 if prefix else 1)
            and split["status"] == ("closed" if prefix else "open_exit"), "Load dependence")
    if prefix:
        require(.000798 < split["line_work"] < .000801 and
                split["control_work"]-split["line_work"] < -.002, "Internal reaction work")
    return result


def independent(root, prefix, fine):
    folder = prefix.replace("-", "_")+"rays"
    grid = runpy.run_path(str(HERE/folder/"check.py"))
    records = table(root, folder+"/results.json")
    cases = grid["CASES"]
    require(len(records) == 2*len(cases) == (10 if prefix else 16), "Ray case count")
    for i, row in enumerate(records):
        horizon, K, eta, status, turns = cases[i % len(cases)]
        t = row["tail"]
        cells = 64 if i < len(cases) else 128
        err = t["max_error"]
        require(key(row) == (NEG,eta,K,horizon) and t["status"] == status and
                t["steps"] == cells*(9 if horizon > 1.5 else 8), "Echo windows")
        require(t["min_gap"] > 0 and t["min_f"] > 0 and max(err.values()) < 1e-5 and
                max(err["fixed_point"],err["last_step"]) < 1e-8 and err["amp_err"] < 1e-7, "Ray residual")
        if prefix:
            require(max(err["impulse"],err["area"],err["refinement"]) < 1e-10, "Wave work")
        elif horizon == 1.75 and status == "closed":
            grid["verify_late"](t)
        a = fine[key(row)]["tail"]
        require(a["status"] == ("pending" if status == "in_transition" else status) and
                len(a["reversal_times"]) == turns == len(t["reversal_times"]), "Independent outcomes")
        if cells == 128:
            for event in ("closure","open_exit"):
                require((a[event] is None and t[event] is None) or
                        abs(a[event]-t[event]) < (1.5e-8 if prefix else 1.1e-7), event)
            for p,q in zip(a["reversal_times"],t["reversal_times"]):
                require(abs(p-q) < 4e-8, "Zero of speed")
            for field, tol in (("speed",4e-5),("heat",3e-8),("W",1.2e-7),("returned",1.2e-7),("mu",8e-7)):
                require(abs(a[field]-t[field]) < tol, "Independent "+field)
            if prefix:
                require(abs(a["impulse"]-t["impulse"]) < 2.4e-8, "Independent impulse")
            x = a["phi"]/.0012
            require(abs(.5*a["u"]**2-.01272*(1-x)**2*(1+2*x)-t["excess"]) < 2e-10, "Barrier")


def verify(root):
    cost = runpy.run_path(str(HERE/"cost.py"))
    cost["check_ascent"]()
    runpy.run_path(str(HERE/"short.py"))["check"](table(root,"echoes.json"))
    for prefix in ("","line-"):
        grids = [primary(root,prefix,n) for n in MESHES]
        for low, high in zip(grids,grids[1:]):
            for k,r in high.items():
                older = low[k]
                require(r["tail"]["status"] == older["tail"]["status"] and
                        r["after"]["status"] == older["after"]["status"], "Outcome drift")
                for field, tol in (("speed",.0001),("W",1e-5),("returned",1e-5),("heat",2e-6)):
                    require(abs(r["tail"][field]-older["tail"][field]) < tol, "Refinement "+field)
                if "turn" in r["after"]:
                    require(abs(r["after"]["turn"]-older["after"]["turn"]) < .00014, "Turn drift")
        fine = grids[-1]
        independent(root,prefix,fine)
        if prefix:
            bounds = table(root,"finite.json")
            require(len(bounds) == 7, "Finite line")
            for b in bounds:
                row = fine[b["f"],b["eta"],b["energy"],1.25]
                t = row["tail"]
                require(cost["tail_box"](t)[0] == b["region"] and b["region"] in ("I","II")
                        and 4.69 < t["R"] < 4.7 and .55 < -t["v"] < .85 and t["mu_s"] > 9.4
                        and b["sufficient_length_above"] < .552 and b["min_exterior_lapse"] > 0
                        and abs(row["after"]["turn"]-b["turn_after_closure"]) < 2e-6, "Echo")
        else:
            report = table(root, "cost.json")
            require(len(report["cases"]) == 8 and len(report["extra_velocity_boxes"]) == 5, "Regions")
            for b in report["cases"]+report["extra_velocity_boxes"]:
                k = (b["f"],b.get("eta",-1),.001 if "group" in b else .01,1.25)
                require(cost["tail_box"](fine[k]["tail"])[0] == b["box"], "Receiver neighborhood")
                for coarse in grids[:2]:
                    for name,tol in zip(("a","H","phi","u","r"),(1e-6,5e-7,2e-8,5e-6,1e-8)):
                        require(abs(coarse[k]["tail"][name]-fine[k]["tail"][name]) < tol, "Cut drift")
    print("Switch predictions, work, both ray grids, receiver regions and finite line passed.")


def rebuild(root):
    root.mkdir()
    commands = []
    for n in reversed(MESHES):
        for prefix,script in (("","switch.py"),("line-","load.py")):
            commands.append([HERE/script,"--steps",str(n),"--output",root/f"{prefix}{n}.json"])
        if n == 8192:
            for folder in ("rays","line_rays"):
                (root/folder).mkdir()
                commands.append([HERE/folder/"check.py","--research",HERE.parent,
                                 "--output",root/folder/"results.json"])

    def execute(args):
        run([sys.executable,"-I","-B",*args],check=True)

    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [pool.submit(execute,args) for args in commands]
        jobs.append(pool.submit(execute,[HERE/"short.py","--output",root/"echoes.json"]))
        jobs.append(pool.submit(execute,[HERE/"segments.py"]))
        for job,script,prefix,extra in ((jobs[0],"cost","",["--research",HERE.parent]),
                                        (jobs[1],"finite","line-",[])):
            job.result()
            jobs.append(pool.submit(execute,[HERE/(script+".py"),"--input",root/(prefix+"8192.json"),
                                             "--output",root/(script+".json"),*extra]))
        for job in jobs:
            job.result()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--output-dir",type=Path,help="rebuild in a new directory")
    group.add_argument("--saved",action="store_true",help="check distributed tables only")
    args = parser.parse_args()
    manifest = (HERE/"inputs.sha256").read_text().splitlines()
    require(len(manifest) == len({s.split("  ")[1] for s in manifest}) == 15, "Input manifest")
    for line in manifest:
        digest, name = line.split("  ")
        require(sha256((HERE.parent/name).read_bytes()).hexdigest() == digest,name)
    root = HERE if args.saved else args.output_dir.resolve()
    if not args.saved:
        rebuild(root)
    verify(root)
