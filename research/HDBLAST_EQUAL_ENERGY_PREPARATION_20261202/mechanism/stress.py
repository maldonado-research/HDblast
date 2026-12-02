"""Stress-test the release-entry margin near the zero inferred from nominal-grid pilot widths."""

import argparse
import json
import runpy
import subprocess
import sys
import tempfile
from pathlib import Path

process = runpy.run_path(str(Path(__file__).with_name("check.py")))["process"]

STUDY = Path(__file__).resolve().parents[1]
WIDTHS = (0.99945, 0.99950, 0.99955)
COARSE_MARGINS = {0.999: -0.0096507, 1.0: 0.0101823}


def summarize(traces, scan, widths, meshes):
    histories = {r["label"]: r for r in process(traces)}
    rows = json.loads(scan.read_text())["rows"]
    expected = {(m, w) for m in meshes for w in widths}
    if {(r["mesh"], r["width_factor"]) for r in rows} != expected or len(
        histories
    ) != len(expected):
        raise ValueError("Incomplete stress-test cases")
    output = []
    for row in rows:
        r = histories[row["label"]]
        if row["budget_amplitude"] != 1.0 or row["onset"] != 0:
            raise ValueError("Unexpected stress-test geometry or budget")
        u = (row["width_factor"] - 0.999) / 0.001
        estimated_margin = (1 - u) * COARSE_MARGINS[0.999] + u * COARSE_MARGINS[1.0]
        predicted, actual = r["frozen_release"], r["release"]
        if predicted is None or actual is None:
            raise ValueError("Stress case missed the release-entry gate")
        output.append(
            dict(
                width_factor=row["width_factor"],
                mesh=row["mesh"],
                label=row["label"],
                proper_emitted_energy=row["emitted_proper_energy"],
                proper_energy_target=row["proper_energy_target"],
                estimated_margin_from_coarse_pair=estimated_margin,
                release_entry_frozen_prediction=predicted,
                live_release=actual,
                first_positive_daughter=r["first_positive_daughter_recorded"],
                birth_t=row["birth"]["left"]["t"] if row["birth"] else None,
                stop=row["status"],
                end_radius=row["end_radius"],
                peak_preformation_phi=r["preformation_peak_phi"],
                friedmann_error=row["friedmann_error"],
            )
        )
    return output


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument(
        "--reuse",
        type=Path,
        help="Reuse scan.json and traces/ from the nominal and refined runs",
    )
    args = ap.parse_args()
    result = dict(
        budget_amplitude=1.0,
        calibration="common_onset_equal_proper_energy",
        coarse_nominal_widths_and_margins=COARSE_MARGINS,
    )
    with tempfile.TemporaryDirectory(prefix="hdblast-release-stress-") as tmp:
        root = args.reuse if args.reuse else Path(tmp)
        for group, folder, widths, meshes in [
            ("rows", root, WIDTHS, ("nominal",)),
            (
                "refinements",
                root / "refined",
                (WIDTHS[0],),
                ("double_mesh", "quad_mesh"),
            ),
        ]:
            traces, scan = folder / "traces", folder / "scan.json"
            if args.reuse is None:
                folder.mkdir(exist_ok=True)
                subprocess.run(
                    [
                        sys.executable,
                        "-I",
                        "-B",
                        str(STUDY / "scan" / "run.py"),
                        "--budgets",
                        "1",
                        "--meshes",
                        *meshes,
                        "--widths",
                        *[str(w) for w in widths],
                        "--onset-only",
                        "--jobs",
                        str(args.jobs),
                        "--traces",
                        str(traces),
                        "--output",
                        str(scan),
                    ],
                    check=True,
                )
            result[group] = summarize(traces, scan, widths, meshes)
    args.output.write_text(
        json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
