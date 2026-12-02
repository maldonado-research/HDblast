"""A current-independent upper bound on final comoving particle kinetic energy."""
import argparse
import json
from pathlib import Path

import numpy as np

from runpy import run_path


def budgets(table, tags, rest, coefficient):
    """Use only the supplied shell trajectory, fields, and particle births."""
    t, a = table[:, 0], table[:, 1]
    middle = (a[:-1] + a[1:]) / 2
    born, birth_radius = tags[:, 0], tags[:, 1]
    if min(born) < t[0] or max(born) > t[-1] or np.any(np.diff(t) <= 0):
        raise ValueError("Incomplete or nonmonotone time grid")
    birth_step = np.searchsorted(t[1:], born, side="left")
    new = np.bincount(birth_step, minlength=len(middle))
    active = np.cumsum(new)
    # Every tag represents an equal-weight positive/negative pair.
    weight = rest / len(tags)
    momentum2 = (tags[:, 5:8] ** 2).sum(axis=1)
    birth_kinetic = weight * np.sum(momentum2 / (np.sqrt(birth_radius**2 + momentum2) + birth_radius))
    # The solver moves first to the step midpoint, then to the right radius.
    # A new pair starts its first half-step at the interpolated birth radius.
    contraction = weight * (
        np.dot(active - new, np.maximum(a[:-1] - middle, 0)) +
        np.sum(np.maximum(birth_radius - middle[birth_step], 0)) +
        np.dot(active, np.maximum(middle - a[1:], 0)))
    electric, magnetic = table[0, 2:5], table[0, 5:8]
    stored = 0.5 * coefficient * a[0]**4 * (electric**2 + magnetic**2)
    incident = (table[1:, 8:11] + table[:-1, 8:11]) / 2
    incoming = np.sum((2 * np.diff(t) * middle**4)[:, None] * incident**2, axis=0)
    return dict(birth_kinetic=float(birth_kinetic), contraction_allowance=float(contraction),
                stored=stored.tolist(), incoming=incoming.tolist(),
                kinetic_ceiling=float(birth_kinetic + contraction + sum(stored) + sum(incoming)),
                final_rest=float(rest * a[-1]))


def evaluate(history, output):
    runner = run_path(str(Path(__file__).with_name("run.py")))
    make_table = run_path(str(runner["AXIAL"] / "live/evolve.py"))["field_table"]
    births = run_path(str(runner["POLARIZATION"] / "orbits/pairs.py"))
    if np.ptp(history["K"]) > 1e-12:
        raise ValueError("Energy identity requires a constant field coefficient")
    records = []
    for group in output["groups"]:
        power, steps = group["log2_pairs"], group["steps"]
        table, tags, rest = runner["build_inputs"](history, make_table, births["seeds"], births["SCRAMBLE"], power, steps)
        cases = {}
        for name, row in group["cases"].items():
            bound = budgets(runner["treatment"](table, name), tags, rest, float(history["K"][0]))
            for predicted, actual in (("stored", "initial_field"), ("incoming", "incoming")):
                np.testing.assert_allclose(bound[predicted], row[actual], atol=1e-12, rtol=2e-11)
            kinetic = row["gas"] - bound["final_rest"]
            if kinetic > bound["kinetic_ceiling"] + 2e-10 * max(1., row["gas"]):
                raise ValueError("Particle kinetic energy exceeded its available supply")
            cases[name] = dict(**bound, final_kinetic=kinetic)
        target = cases["both"]["final_kinetic"]
        other_supply = cases["incoming_only"]["kinetic_ceiling"]
        axial_minimum = max(0., target - other_supply)
        fraction = axial_minimum / cases["both"]["stored"][2]
        required = dict(target_kinetic=target, available_without_axial_storage=other_supply,
                        minimum_axial_energy=axial_minimum, minimum_energy_fraction=fraction,
                        minimum_amplitude_fraction=float(np.sqrt(fraction)))
        records.append(dict(log2_pairs=power, steps=steps, seed=group["seed"],
                            cases=cases, required_initial_storage=required))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", type=Path, required=True, help="dedicated_half.npz produced by fields/extract.py")
    parser.add_argument("--results", type=Path, required=True, help="Output of run.py")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with np.load(args.history) as history:
        records = evaluate(history, json.loads(args.results.read_bytes()))
    args.output.write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
