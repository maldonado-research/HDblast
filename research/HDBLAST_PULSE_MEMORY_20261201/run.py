"""Change the axial initial field and incoming characteristic independently on the same shell."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

import numpy as np


HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent
DRESSED = RESEARCH / "HDBLAST_DRESSED_VECTOR_20261129"
PREVIOUS = RESEARCH / "HDBLAST_VECTOR_PULSE_20261129"
AXIAL = RESEARCH / "HDBLAST_AXIAL_CURRENT_20261121"
POLARIZATION = RESEARCH / "HDBLAST_POLARIZATION_20261121"
END = 7.05
# The first group changes only the collision seed. The last two use the same finer birth tags.
SETTINGS = [(12, 2048, s) for s in (18431, 18437, 18451)] + [(13, 2048, 70163), (13, 4096, 70163)]
CONDITIONS = {"both": (True, True), "stored_only": (True, False),
              "incoming_only": (False, True), "neither": (False, False)}


def build_inputs(history, field_table, seeds, scramble, power, steps):
    table = field_table(history, END, steps, None)
    mark = {"time": END, "D": float(np.interp(END, history["t"], history["D"]))}
    birth_seed = scramble + {12: 1, 13: 71}[power]
    tags = seeds(history, mark, power, birth_seed)
    tags[:, 1] = np.interp(tags[:, 0], history["t"], history["a"])
    if not (table.shape == (steps + 1, 14) and tags.shape == (2**power, 8)
            and history["D"][0] == 0 and np.min(tags[:, 0]) >= table[0, 0]):
        raise ValueError("Unexpected pulse start, field table or birth records")
    return table, tags, mark["D"]


def treatment(table, condition):
    fields = table.copy()
    stored, incoming = CONDITIONS[condition]
    if not stored:
        # Only the initial row supplies field data to the live Maxwell update.
        fields[0, [4, 7]] = 0.0
    if not incoming:
        fields[:, 10] = 0.0
    return fields


def solve(binary, table, tags, total_rest, density, seed, condition, work):
    steps = len(table) - 1
    path = work / f"{len(tags)}-{steps}-{seed}-{condition}"
    path.mkdir()
    treatment(table, condition).tofile(path / "fields")
    tags.tofile(path / "births")
    arguments = [binary, path / "fields", path / "births", total_rest, 2, max(1, steps//128),
                 density, seed, path / "counts", path / "tracks", path / "trace", path / "ledger",
                 0, path / "events", 2, DRESSED / "live/DRESSED.txt"]
    subprocess.run(list(map(str, arguments)), check=True)
    counts = np.loadtxt(path / "counts")
    tracks = np.fromfile(path / "tracks").reshape((-1, 4))
    stress = np.fromfile(path / "trace.stress").reshape((-1, 10))
    ledger = [np.fromstring(line, sep=" ") for line in (path / "ledger").read_text().splitlines()]
    initial, final, incoming, outgoing, current_work, gas_work = ledger[:6]
    gas, injected, expansion, _, _ = ledger[6]
    residual = max(np.max(abs(final - initial - incoming + outgoing + current_work)),
                   abs(gas - injected - expansion - gas_work.sum()),
                   np.max(abs(current_work - gas_work))) / max(gas, initial.sum(), incoming.sum(), 1.)
    if residual > 2e-10 or not np.isfinite(tracks).all() or len(tracks) != 2*len(tags):
        raise ValueError("Energy closure or finite-population check failed")
    _, count, energy, _, xx, yy, zz, xy, xz, yz = stress[-1]
    tensor = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])/energy
    momenta = tracks[:, 1:]
    gamma = np.sqrt(1. + (momenta*momenta).sum(axis=1))
    direct = (momenta.T / gamma) @ momenta / gamma.sum()
    if count != len(tracks) or not np.allclose(tensor, direct, atol=1e-13, rtol=1e-12):
        raise ValueError("Independent final pressure reconstruction differs")
    expected_gas = total_rest * table[-1, 1] * gamma.mean()
    if not np.isclose(gas, expected_gas, rtol=2e-12, atol=1e-13):
        raise ValueError("Independent final particle energy differs")
    schedule, ceiling = (path / "events.schedule").read_text().split()
    return dict(schedule=schedule, proposals=counts[:3].astype(int).tolist(),
                events_by_charge=counts[3:6].astype(int).tolist(),
                max_pair_energy_bound_over_M=float(ceiling), gas=gas, injected=injected,
                expansion=expansion, work_to_gas=gas_work.tolist(), kinetic_gas=gas-total_rest*table[-1,1],
                comoving_axial_shear=float(gas*(tensor[2, 2] - np.trace(tensor)/3)), initial_field=initial.tolist(),
                incoming=incoming.tolist(), outgoing=outgoing.tolist(), final_field=final.tolist(),
                Q=float(tensor[2, 2] - np.trace(tensor)/3), pressures=np.linalg.eigvalsh(tensor).tolist(),
                mean_gamma=float(gamma.mean()), conservation_residual=float(residual))


def calculate(jobs, work):
    runpy.run_path(str(DRESSED / "study.py"))["authenticate"]()
    subprocess.run([sys.executable, "-I", "-B", str(AXIAL / "fields/extract.py"),
                    "--study", str(POLARIZATION), "--cases", "dedicated_half", "--end", "7.0505",
                    "--jobs", "1", "--output-dir", str(work), "--output", str(work / "radial.json")], check=True)
    with np.load(work / "dedicated_half.npz") as data:
        h = dict(data)
    binary = runpy.run_path(str(DRESSED / "live/evolve.py"))["build"](PREVIOUS / "live", RESEARCH, work)
    input_builder = runpy.run_path(str(AXIAL / "live/evolve.py"))["field_table"]
    orbits = runpy.run_path(str(POLARIZATION / "orbits/pairs.py"))
    density = float(h["action"])/(6.*float(h["daughter_mass_L"])**3)
    archived = json.loads((DRESSED / "live/COMPARISON.json").read_text())
    baselines = {(g["log2_pairs"], g["steps"], g["seed"]): g for g in
                 archived["low_resolution_repeats"] + archived["higher_resolution_groups"]}
    groups = []
    for power, steps, seed in SETTINGS:
        table, tags, rest = build_inputs(h, input_builder, orbits["seeds"], orbits["SCRAMBLE"], power, steps)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            futures = {name: pool.submit(solve, binary, table, tags, rest, density, seed, name, work)
                       for name in CONDITIONS}
            cases = {name: future.result() for name, future in futures.items()}
        baseline = baselines[(power, steps, seed)]
        old = baseline["results"]["K"]
        tag_hash = hashlib.sha256(tags.tobytes()).hexdigest()
        control = cases["both"]
        for row in cases.values():
            if row["schedule"] != baseline["schedule_hash"] or row["proposals"] != baseline["charge_proposals"]:
                raise ValueError("Pair proposals or random clock mismatch")
        if (tag_hash != baseline["birth_hash"] or control["events_by_charge"] != old["events_by_charge"]
                or not np.allclose([control["gas"], control["Q"], control["pressures"][-1]],
                                   [old["gas"], old["Q"], old["Pmax"]], rtol=2e-10, atol=2e-12)):
            raise ValueError("Unaltered run differs from archived K-matrix control")
        print(power, steps, seed, {key: (round(v["gas"],5), round(v["Q"],5)) for key,v in cases.items()}, flush=True)
        groups.append(dict(log2_pairs=power, steps=steps, seed=seed, birth_hash=tag_hash, cases=cases))
    results = {"initial_time": float(h["t"][0]), "end_time": END, "collision_law": "coupled K-matrix",
               "groups": groups}
    ceiling = runpy.run_path(str(HERE / "energy_ceiling.py"))["evaluate"](h, results)
    audit = runpy.run_path(str(HERE / "field_bound/audit.py"))["audit"]
    bounds = [audit(h, t) for t in (6.6805, END)]
    continuum = runpy.run_path(str(HERE / "continuum.py"))["evaluate"](h, bounds[-1])
    return {"results.json": results, "energy_ceiling.json": ceiling,
            "field_bound/bounds.json": bounds, "continuum.json": continuum}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path, help="A new or empty directory outside the research tree")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--verify", action="store_true", help="Compare all regenerated JSON records to the archived results")
    args = parser.parse_args()
    output = args.output_dir.resolve()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if output.is_relative_to(RESEARCH) or (output.exists() and (not output.is_dir() or any(output.iterdir()))):
        parser.error("--output-dir must be a new or empty directory outside the research tree")
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hdblast-pulse-memory-") as tmp:
        products = calculate(args.jobs, Path(tmp))
    compare = runpy.run_path(str(PREVIOUS / "study.py"))["compare"]
    for relative, data in products.items():
        path = output / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
        if args.verify:
            actual = json.loads(path.read_bytes())
            expected = json.loads((HERE / relative).read_bytes())
            compare(actual, expected, relative)
            print(f"Reproduced {relative}", flush=True)


if __name__ == "__main__":
    main()
