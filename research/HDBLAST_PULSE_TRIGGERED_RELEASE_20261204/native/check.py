"""Compile and run the original finite 5D collar with the added scalar present from launch."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from prepare import prepare

BOOST = Path("HDBLAST_POLARIZATION_20261121/parent/parent/parent/prior/boost")
EMITTER = Path("HDBLAST_POLARIZATION_EMITTER_20261203/live")
GEOMETRY = Path("HDBLAST_CONTRACTING_CONTINUATION_20261203/live")
# Parent trace indices, followed by nine added observables in prepare.py.
T, A, I, O, X, B, K, H, MU = 0, 17, 21, 22, 23, 24, 25, 26, 27
Y, VEL, WORK, HEAT, EXPANSION, INCIDENT, OUTGOING, RAD, POTENTIAL = range(53, 62)
PARENT_FIELDS = [T, A, H, I, X, B, K]
OPERATORS = ("disabled", "even", "axial")
CUTOFF = .0032
BALANCES = {"friedmann_error": 1e-8, "source_balance_error": 1e-8, "surface_balance_error": 1e-8,
            "sheet_balance_error": 1e-8, "driver_balance_error": 1e-8, "fluid_balance_error": 1e-9,
            "trigger_balance_error": 1e-9}


def build(binary, research):
    cpp = binary.with_suffix(".cpp")
    prepare(cpp)
    includes = [research/path for path in (BOOST, EMITTER, GEOMETRY)]
    subprocess.run([os.environ.get("CXX", "g++"), "-O3", "-std=c++17",
                    *[f"-I{path}" for path in includes], cpp, "-o", binary], check=True)


def simulate(case, binary, research, reference, angles, trace_file):
    grid, angle, mode = case
    cells = {"quad_mesh": 96, "oct_mesh": 192}[grid]
    theta = angles[angle]
    # Exact #216 joined.run invocation, truncated during the first illumination.
    # The original source switches on its own finite-energy emitter (arg 34 == 3).
    args = [cells, .002, .123, CUTOFF, .4998200679213546, 3.978390411532412, .04,
            cells//4, .08, 2.5, 0, .53, .003, .95, 1.05, .5265, .003,
            .36, .01, 3400., .05, 120., 4e12, 2e-15, .03, 6e-14, 40., 1e7, 18.,
            2, 1.0415592372880226e54, research/BOOST/"BOOST_TABLE.dat", 1,
            3, 1511.7043847258083, 0., trace_file, 66.53692346204019, 6046.817538903233,
            116.64192840712242, .0615, math.cos(theta), math.sin(theta), OPERATORS.index(mode)]
    run = subprocess.run([binary, *map(str, args)], capture_output=True, text=True, check=True)
    diagnostics = {line.split()[0]: float(line.split()[1]) for line in run.stdout.splitlines()}
    data = np.fromfile(trace_file, dtype=np.float64).reshape(-1, 62)
    if not np.isfinite(data).all() or np.any(np.diff(data[:, T]) <= 0):
        raise ArithmeticError("Invalid early native trace")
    errors = {key: diagnostics[key] for key in BALANCES}
    if any(v >= BALANCES[k] for k, v in errors.items()):
        raise ArithmeticError(f"Native ledger/constraint bound failed: {errors}")
    if diagnostics.get("continuation_guard") or diagnostics["min_bulk_mass"] <= 0:
        raise ArithmeticError("Early geometry failed an inherited guard")
    if diagnostics["min_combined_potential"] < -1e-18 or np.min(data[:,POTENTIAL]) < -1e-18:
        raise ArithmeticError("Left positive early scalar potential domain")
    row = dict(crossed=bool(diagnostics.get("first_saddle")), checks=errors,
               steps=int(diagnostics["steps"]), minimum_bulk_mass=diagnostics["min_bulk_mass"],
               minimum_combined_potential=diagnostics["min_combined_potential"],
               minimum_lapse=diagnostics["min_lapse"], minimum_radial_gradient_norm=diagnostics["min_radial_gradient_norm"],
               max_inward_radius_derivative=diagnostics["max_inward_radius_derivative"],
               minimum_areal_radius=diagnostics["min_areal_radius"], source_initial_energy=diagnostics["source_U0"])
    if not row["crossed"]:
        if mode != "disabled" or abs(data[-1,T]-CUTOFF)>1e-14 or np.max(np.abs(data[:,[Y,VEL,RAD]])) > 0:
            raise ArithmeticError("Missing expected crossing or failed uncoupled control")
        # End is truncated to a different final partial step in the two runs.
        control, parent = data[:-1, PARENT_FIELDS], reference[:len(data)-1, :]
        err = float(np.max(np.abs(control-parent)))
        if err > 1e-9:
            raise ArithmeticError(f"Disabled coupled solver failed independent #216 trace replay: {err}")
        row.update(end_time=data[-1,T], max_abs_q_over_saddle=float(np.max(np.abs(data[:,Y]))),
                   max_mismatch_seven_parent_columns=err)
        return row
    left, right = data[-2:]
    if not (left[Y] < 1 <= right[Y]) or np.any(data[:-1,Y]>=1):
        raise ArithmeticError("Native trajectory does not bracket the first saddle")
    weight = (1-left[Y])/(right[Y]-left[Y])
    state = left + weight*(right-left)
    # Scalar supply fraction uses unweighted incident density and accounts for the tiny change in a.
    power = 2*np.r_[data[:-1,I],state[I]]**2
    widths = np.diff(np.r_[data[:-1,T],state[T]])
    shell_fluence = float(np.sum(.5*(power[1:]+power[:-1])*widths))
    q_work = state[WORK]
    scalar_energy = .5*state[VEL]**2 + state[POTENTIAL]
    if q_work <= 0 or not 0 < scalar_energy/shell_fluence < 1:
        raise ArithmeticError("Invalid early scalar energy transfer")
    # Relative change of outgoing signal at the same shell time against the independent #216 run.
    incident_0 = float(np.interp(state[T],reference[:,0],reference[:,3]))
    electric_0 = float(np.interp(state[T],reference[:,0],reference[:,4]))
    row.update(bracket=[left[T],right[T]], bracket_q_over_saddle=[left[Y],right[Y]], crossing_time=state[T],
               radius=state[A], H=state[H], mu=state[MU], velocity=state[VEL], I=state[I], X=state[X], B=state[B], k=state[K],
               scalar_energy=scalar_energy, integrated_scalar_work=q_work, deposited_heat_density=state[HEAT],
               expansion_transfer=state[EXPANSION], incident_fluence=shell_fluence,
               scalar_share_incident=scalar_energy/shell_fluence, old_phi=state[18],
               source_returned_energy=state[12], radiation_density=state[RAD],
               delta_reflected_over_parent_incident=(state[O]-electric_0+incident_0)/incident_0,
               delta_incident_over_parent_incident=(state[I]-incident_0)/incident_0,
               minimum_added_potential=float(np.min(data[:,POTENTIAL])))
    return row


def calculate(research):
    angles = json.loads((research/"HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json").read_text())["selected_angles"]
    cases = [(g, a, m) for g in ("quad_mesh","oct_mesh") for a in ("center","half_positive") for m in OPERATORS]
    with np.load(HERE.parent/"early/history.npz", allow_pickle=False) as fixture:
        traces = {k: fixture[k] for k in fixture}
    result = {}
    with tempfile.TemporaryDirectory(prefix="hdblast-native-release-") as tmp:
        work = Path(tmp)
        binary = work/"trigger"
        build(binary, research)
        def execute(case):
            grid, angle, mode = case
            label = f"{grid}_{angle}"
            return label, mode, simulate(case, binary, research, traces[label], angles, work/f"{label}_{mode}.bin")
        with ThreadPoolExecutor(max_workers=2) as workers:
            for label, mode, row in workers.map(execute, cases):
                result.setdefault(label,{})[mode]=row
    for angle in ("center", "half_positive"):
        for mode in ("even", "axial"):
            coarse=result["quad_mesh_"+angle][mode]
            fine=result["oct_mesh_"+angle][mode]
            if abs(coarse["crossing_time"]-fine["crossing_time"]) > 8e-9:
                raise ArithmeticError("Early coupled crossing failed its registered radial refinement check")
    return {"from_launch":result}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, default=HERE.parents[1])
    p.add_argument("--output", type=Path, required=True)
    args=p.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(calculate(args.research.resolve()), indent=2, sort_keys=True, allow_nan=False)+"\n")
