"""Reconstruct the two moving radial collars and measure their Maxwell return gains."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import subprocess
import tempfile

import numpy as np


AXIAL = "HDBLAST_AXIAL_CURRENT_20261121"
POLAR = "HDBLAST_POLARIZATION_20261121"
POST = "HDBLAST_POSTBIRTH_LAUNCH_20261202"


def build(research, scratch):
    instrument = runpy.run_path(str(research / AXIAL / "return/geometry.py"))["instrument"]
    exe, prior = instrument(research / POLAR, scratch)
    source = scratch / "probe.cpp"
    code = source.read_text()
    # Keep the pre-existing manufactured wave but translate its clock to each birth.
    # Its probe carries zero background stress and the outer perturbation is zero.
    changes = {
        "static double wave_time=0.;": "static double wave_time=0., birth_clock=0.;",
        "6.252": "(birth_clock+.004)",
        "double last_probe_print=-1., previous_geometry=-1.;":
            """double last_probe_print=-1., previous_geometry=-1.;
    std::ifstream onset(std::string(argv[35])+".birth");
    if(!(onset>>birth_clock)) throw std::runtime_error("Missing birth clock");""",
        "capture_geometry=t>=6.248": "capture_geometry=t>=birth_clock-.0004",
        "const double head[]={t,y[s.index(0,3)],y[s.index(0,4)],test_drive(t)};":
            """const double inc=y[s.index(0,I)], field=wall(y,inc).x;
            const double head[]={t,y[s.index(0,3)],y[s.index(0,4)],test_drive(t),field,inc};""",
        "if(t<.020 || t>6.24 || t-last_probe_print>=.0004)":
            "if(false)",  # only the node recorder is used in this experiment
    }
    for old, new in changes.items():
        expected = 3 if old == "6.252" else 1
        if code.count(old) != expected:
            raise ValueError(("Unexpected upstream wave recorder", old, code.count(old)))
        code = code.replace(old, new)
    source.write_text(code)
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-I", str(prior/"boost"),
                    str(source), "-o", str(exe)], check=True)
    return exe, prior


def record(name, row, age, exe, prior, parent_api, meta, hist_dir, work, scratch):
    trace = scratch / (name + ".bin")
    birth = row["birth_left"]
    (scratch / (trace.name + ".birth")).write_text(repr(birth))
    trace, diag = parent_api["solve"](row["amplitude"], row["mesh_multiplier"], prior, exe, meta,
                                     scratch, row["buffered_end"])
    settings = json.loads((prior/"prior/envelope/ENVELOPE.json").read_bytes())["parameters"]["mass_4e12"]
    cells = row["mesh_multiplier"] * settings["late_cells"]
    raw = np.fromfile(str(trace)+".nodes").reshape(-1, 6+20*cells)
    t, reference, zero, drive, field, incident = raw[:, :6].T
    geo = raw[:, 6:].reshape(-1,cells,4,5)
    if (not np.isfinite(raw).all() or not t[0] < birth < birth+age < t[-1]
            or np.any(np.diff(t) <= 0) or np.any(zero != 0) or not np.any(reference)):
        raise ValueError(("Incomplete independent background or failed test-wave controls", name))
    mask = (t >= birth) & (t <= birth+age)
    with np.load(hist_dir / (name + ".npz"), allow_pickle=False) as h:
        if abs(h["t"][0]-birth) > 2e-12 or np.any(geo[:,:,:,0] <= 0) or np.any(geo[:,:,:,3] <= 0):
            raise ValueError(("Unmatched first birth or nonpositive metric", name))
        error = {}
        for key, data in (("a",geo[:,0,0,0]), ("X",field), ("incoming",incident)):
            err = float(np.max(abs(data[mask]-np.interp(t[mask],h["t"],h[key]))))
            if err > 2e-10 * (1+np.max(abs(data[mask]))):
                raise ValueError((name, key, "Geometry recorder and archived charged parent disagree", err))
            error[key] = err
    with tempfile.NamedTemporaryFile(dir=work, suffix=".npz", delete=False) as staging:
        target = Path(staging.name)
    try:
        np.savez_compressed(target, t=t, geo=geo, reference=reference, drive=drive, depth=settings["depth"])
        target.replace(work / (name+".npz"))
    finally:
        target.unlink(missing_ok=True)
    print("Recorded geometry", name, flush=True)
    return dict(cells=cells, rows=len(t), start=float(t[0]), end=float(t[-1]),
                birth=birth, matched_end=birth+age, background_node_absolute_error=error,
                native_manufactured_peak=float(max(abs(reference))), end_report=diag["end_tau"])


def check(name, report, work, response):
    with tempfile.TemporaryDirectory(prefix="hdblast-test-wave-") as tmp:
        scratch = Path(tmp)
        g = response["prepare"](work / (name+".npz"), scratch)
        elapsed = report["matched_end"]-report["birth"]
        # Include both flanking nodes when bounding spatial extrema in the time interval.
        left = np.searchsorted(g["t"],report["birth"], side="right")-1
        right = np.searchsorted(g["t"],report["matched_end"], side="left")+1
        report["characteristic_gain"] = response["continuum_cap"](
            {**g,"geo":g["geo"][left:right]}, elapsed)
        local_bound = runpy.run_path(str(Path(__file__).with_name("local_gain.py")))["cap"]
        report["signed_characteristic_gain"] = local_bound(g["geo"][left:right],float(g["depth"]),elapsed)
        sharp = report["signed_characteristic_gain"]["I_peak_over_E_peak_upper"]
        if sharp >= report["characteristic_gain"]["I_peak_over_E_peak_upper"]:
            raise ValueError("Signed characteristic comparison failed to improve the prior bound")
        in_window = (g["t"] >= report["birth"]) & (g["t"] <= report["matched_end"])
        report["matched_test_wave_peak_ratio"] = float(np.max(abs(g["reference"][in_window]))
                                                     / np.max(abs(g["drive"][in_window])))
        if report["matched_test_wave_peak_ratio"] > sharp:
            raise ValueError("Finest sampled native test wave exceeds the analytic ceiling")
        drive = np.zeros((len(g["t"]),3))
        drive[:,2] = g["drive"]
        controls = []
        standard = None
        # Test temporal refinement on both amplitudes at native collar resolution.
        # Check spatial refinement there as well. All six are compared with an
        # independent wave integrated on the parent solver's own RK stages.
        settings = [(1,.06), (1,.03), (2,.06)] if report["cells"]==6 else [(1,.06)]
        for refine, cfl in settings:
            inward, diagnostics = response["calculate"](g,scratch,g["t"],drive,refine,cfl)
            if np.any(inward[:,:2] != 0):
                raise ValueError(("Unforced transverse field",name))
            difference = float(np.max(abs(inward[:,2]-g["reference"])))
            if difference > 5e-4*report["native_manufactured_peak"]:
                raise ValueError((name, "Independent manufactured wave disagreement",
                                  difference, report["native_manufactured_peak"]))
            if standard is None:
                standard = inward[:,2].copy()
            controls.append(dict(cells=diagnostics["cells"], cfl=cfl,
                                 absolute_error_independent_wave=difference,
                                 relative_error_independent_wave=difference/report["native_manufactured_peak"],
                                 max_abs_difference_from_standard=float(np.max(abs(inward[:,2]-standard))),
                                 field_over_drive=diagnostics["peak_return_over_peak_wall"][2],
                                 bulk_ledger_relative_residual=diagnostics["peak_bulk_balance_residual_over_scale"][2]))
        report["manufactured_checks"] = controls
        return report


def run(research, histories, work, output, jobs):
    work.mkdir(parents=True, exist_ok=True)
    archive = json.loads((research/POST/"parent/results.json").read_bytes())
    parent_api = runpy.run_path(str(research/POST/"parent/extract.py"))
    response = runpy.run_path(str(research/AXIAL/"return/response.py"))
    meta = json.loads((research/POLAR/"parent/parent/history/markers.json").read_bytes())
    with tempfile.TemporaryDirectory(prefix="hdblast-return-geometry-") as folder:
        scratch = Path(folder)
        exe, prior = build(research, scratch)
        runs = archive["runs"]
        names = sorted(runs, key=lambda name:(runs[name]["mesh_multiplier"],name))
        def one(name):
            return record(name,runs[name],archive["matched_age"],exe,prior,parent_api,meta,
                          histories,work,scratch)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            records = dict(zip(names,pool.map(one,names)))
            completed = dict(zip(names,pool.map(lambda k: check(k,records[k],work,response),names)))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps({"runs":completed}, indent=2, sort_keys=True, allow_nan=False)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("research","histories","work","output"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    opt = p.parse_args()
    if opt.jobs < 1:
        p.error("positive parallel job count required")
    run(opt.research.resolve(), opt.histories.resolve(), opt.work.resolve(), opt.output.resolve(), opt.jobs)
