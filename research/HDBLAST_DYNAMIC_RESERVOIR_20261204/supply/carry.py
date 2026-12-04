"""Replay the pinned #216 solver with a spectator transfer matrix and density-clock audits."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

RESEARCH = Path(__file__).resolve().parents[2]
PARENT_CPP = RESEARCH / "HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/native/parent.cpp.gz"
HOLDOUT = RESEARCH / "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
BOOST = RESEARCH / "HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/boost"
HEADERS = [BOOST, RESEARCH / "HDBLAST_POLARIZATION_EMITTER_20261203/live",
           RESEARCH / "HDBLAST_CONTRACTING_CONTINUATION_20261203/live"]
LAUNCH_ENERGY = 0.0006
RHO_ON = 1.45e-9


def build(directory):
    raw = gzip.decompress(PARENT_CPP.read_bytes())
    if hashlib.sha256(raw).hexdigest() != "3724b9c06ab401232b7280e8ca7a9709bd138347c010d901597480c8e68d03a3":
        raise ValueError("Wrong generated parent")
    source = raw.decode()

    def change(old, new):
        nonlocal source
        if source.count(old) != 1:
            raise ValueError(f"Missing or ambiguous parent insertion: {old}")
        source = source.replace(old, new)

    change("    COUNT\n};", "    XX, UX, XU, UU, WXX, WUU, WXU, COUNT\n};")
    change("    y[A_W] = 2;", "    y[XX]=1.; y[UU]=1.;\n    y[A_W] = 2;")
    change("        dy[PHI] = pi;", """        // Shielded passive probe, both unit source phases in wall proper time.
        dy[XX]=4.*y[UX]-.5*h*y[XX]; dy[UX]=-4.*y[XX]+.5*h*y[UX];
        dy[XU]=4.*y[UU]-.5*h*y[XU]; dy[UU]=-4.*y[XU]+.5*h*y[UU];
        dy[WXX]=h*(y[UX]*y[UX]-y[XX]*y[XX]);
        dy[WUU]=h*(y[UU]*y[UU]-y[XU]*y[XU]);
        dy[WXU]=h*(y[UX]*y[UU]-y[XX]*y[XU]);
        dy[PHI] = pi;""")
    change("    while (t + 1e-13 < end) {", """    auto clock_audit=[&](double now){
        out["clock_audit_max_a"]=std::max(out["clock_audit_max_a"],y[A_W]);
        if(!envelope_active)
            out["pre_average_max_phi"]=std::max(out["pre_average_max_phi"],y[PHI]);
        if(y[PHI]>.04) {
            if(!out.count("first_above_04")) out["first_above_04"]=now;
            if(!envelope_active) return;  // The separate max-phi audit disqualifies this handoff.
            const double rho=oscillator(y).energy;
            if(!out.count("min_armed_dust") || rho<out["min_armed_dust"]) {
                out["min_armed_dust"]=rho;
                out["min_armed_dust_time"]=now;
            }
        }
    };
    while (t + 1e-13 < end) {
        clock_audit(t);""")
    change('    out["steps"] = steps;', '''    clock_audit(t);
    out["xx"]=y[XX]; out["ux"]=y[UX]; out["xu"]=y[XU]; out["uu"]=y[UU];
    out["wxx"]=y[WXX]; out["wuu"]=y[WUU]; out["wxu"]=y[WXU];
    out["steps"] = steps;''')
    cpp = directory / "carry.cpp"
    cpp.write_text(source)
    binary = directory / "carry"
    subprocess.run([os.environ.get("CXX", "g++"), "-O3", "-std=c++17",
                    *[f"-I{p}" for p in HEADERS], cpp, "-o", binary], check=True)
    return binary


def run(binary, row, rebudget=False):
    cells = {"quad_mesh": 96, "oct_mesh": 192}[row["grid"]]
    angle = row["angle_radians"]
    budget_ratio = 1 - LAUNCH_ENERGY / row["U0"] if rebudget else 1.
    args = [
        cells, .002, .123, 30., .4998200679213546, 3.978390411532412, .04,
        cells // 4, .08, 2.5, 0, .53, .003, .95, 1.05, .5265, .003, .36, .01, 3400.,
        .05, 120., 4.e12, 2.e-15, .03, 6.e-14, 40., 1.e7, 18., 2,
        1.0415592372880226e54, BOOST / "BOOST_TABLE.dat", 1, 3, 1511.7043847258083,
        0., os.devnull, 66.53692346204019, 6046.817538903233, 116.64192840712242,
        .0615 * budget_ratio, math.cos(angle), math.sin(angle),
    ]
    out = subprocess.run([binary, *map(str, args)], check=True, capture_output=True, text=True)
    data = {parts[0]: float(parts[1]) for line in out.stdout.splitlines()
            if len(parts := line.split()) == 2}
    if not rebudget:
        for k in ("t", "a", "H", "phi", "pi", "chi_energy", "X", "B", "sheet", "mu"):
            np.testing.assert_allclose(data["final_" + k], row["final"][k], rtol=3.e-10, atol=0.)
        if data["stop_radius_limit"] != 1. or data["pre_average_max_phi"] > .04:
            raise ArithmeticError("Parent continuation or scalar-clock mount changed")
        if data["min_armed_dust"] <= RHO_ON or data["handover_time"] >= data["first_above_04"]:
            raise ArithmeticError("Density gate opened before the handoff")
    else:
        np.testing.assert_allclose(data["source_U0"] + LAUNCH_ENERGY, row["U0"], rtol=3e-14, atol=0.)
    transfer = np.array([[data["xx"], data["xu"]], [data["ux"], data["uu"]]])
    work = np.array([[data["wxx"], data["wxu"]], [data["wxu"], data["wuu"]]])
    ledger = np.linalg.norm(transfer.T @ transfer - np.eye(2) - work)
    determinant = abs(np.linalg.det(transfer) - 1.)
    if max(ledger, determinant) > 2e-8:
        raise ArithmeticError("Passive source failed transfer or expansion-energy ledger")
    z = transfer[:, 0]
    result = dict(
        transfer=transfer.tolist(), expansion_work_matrix=work.tolist(),
        late_energy_from_rest=float(LAUNCH_ENERGY * (z @ z)),
        late_phase_from_rest=math.atan2(z[1], z[0]), time=data["final_t"], radius=data["final_a"],
        min_armed_dust=data.get("min_armed_dust"), min_armed_dust_time=data.get("min_armed_dust_time"),
        max_pre_average_phi=data["pre_average_max_phi"], first_above_04=data.get("first_above_04"),
        handover_time=data.get("handover_time"), max_radius=data["clock_audit_max_a"],
        step_count=int(data["steps"]),
        max_pre_gate_leak=max(0., (RHO_ON - data.get("min_armed_dust", RHO_ON)) / RHO_ON),
        energy_ledger_error=float(ledger), determinant_error=float(determinant),
    )

    if rebudget:
        flags = [("upper_radius_limit", "stop_radius_limit"), ("source_reentry", "source_reentry_stop"),
                 ("continuation_guard", "continuation_guard"), ("contraction_limit", "stop_contraction_limit"),
                 ("turnaround", "stop_turnaround")]
        status = next((name for name, key in flags if data.get(key)), "other_parent_stop")
        snapshot = {key.removeprefix("final_"): value for key, value in data.items()
                    if key.startswith("final_")}
        result.update(status=status, final=snapshot, original_total_per_copy=row["U0"],
                      high_frequency_initial_per_copy=data["source_U0"], low_frequency_initial_per_copy=LAUNCH_ENERGY,
                      fraction_of_original_high_frequency_fluence=budget_ratio,
                      gate_stayed_closed=(result["max_pre_average_phi"] <= .04 and
                                         result["max_pre_gate_leak"] == 0.),
                      parent_continuation_guard=data.get("continuation_guard"))
    return row["label"], result


def compute(jobs, rebudget=False):
    rows = json.loads(HOLDOUT.read_bytes())["rows"]
    cases = [r for r in rows if r["status"] == "upper_radius_limit"]
    if len(cases) != 4:
        raise ValueError("Expected four trajectories")
    with tempfile.TemporaryDirectory(prefix="hdblast-carry-") as tmp:
        binary = build(Path(tmp))
        with ThreadPoolExecutor(max_workers=jobs) as threads:
            results = dict(threads.map(lambda r: run(binary, r, rebudget), cases))
    return dict(omega=4., initial_radius=2., initial_energy=LAUNCH_ENERGY,
                initial_phase=0., rho_on=RHO_ON, rows=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--rebudget", action="store_true", help="Debit the slow-mode charge from the original high-frequency source")
    args = p.parse_args()
    if args.jobs < 1:
        p.error("Positive worker count required")
    result = compute(args.jobs, args.rebudget)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")
