"""Branch the live return state into specified resolved phases and evolve to phi=.012."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import runpy
import shlex
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
GRIDS = ("quad_mesh", "oct_mesh")


def build(research, work):
    primary = runpy.run_path(str(HERE.parent / "live/run.py"))
    old, driver, cfg, invoke, runner = primary["build"](research, work)
    cpp = work / "scan.cpp"
    s = cpp.read_text()
    change = old["replace_once"]
    s = change(
        s, '#include "events.hpp"', '#include "events.hpp"\n#include "recross.hpp"'
    )
    s = change(s, "if (argc != 42)", "if (argc != 43)")
    # No binary samples are needed from the pre-branch history.
    start = s.index("        const bool trace_due =")
    stop = s.index(";", start)
    s = s[:start] + "        const bool trace_due = false" + s[stop:]
    s = change(
        s,
        "        // During and just before the localized drive",
        """        if(envelope_active && y[PI]<0. && y[PHI]>support_begin+support_width &&
           y[PHI]-(support_begin+support_width)<2.*(-y[PI])*dt) {
            recross_group(s,y,t,dt,dt0,std::stoi(argv[42])==1,out);break;
        }
        // During and just before the localized drive""",
    )
    cpp.write_text(s)
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-I",
            str(research / primary["POLAR"] / "parent/parent/parent/prior/boost"),
            "-I",
            str(research / primary["PREVIOUS"] / "live"),
            "-I",
            str(HERE.parent / "live"),
            "-I",
            str(HERE),
            str(cpp),
            "-o",
            str(work / "scan"),
        ],
        check=True,
    )
    return old, driver, cfg, invoke, runner


def solve(context, grid, work):
    old, driver, cfg, invoke, runner = context
    omega = old["TWO_MODE_SCALE"]
    g1 = math.sqrt(omega) * old["TWO_MODE_G1"]
    g2 = 3 * math.sqrt(omega)
    command = work / (grid + ".sh")
    binary = work / (grid + ".bin")
    args = [
        3,
        omega,
        0.0,
        binary,
        g1,
        4 * omega,
        g2,
        old["ISOLATED_FLUENCE"],
        int(grid == "oct_mesh"),
    ]
    command.write_text(
        invoke.read_text().rstrip() + " " + shlex.join(list(map(str, args))) + "\n"
    )
    command.chmod(0o700)
    factor, cells = driver["METHODS"][grid]
    settings = dict(
        cfg,
        end=30.0,
        sample=0,
        cfl=cfg["cfl"] * factor,
        early_cells=cfg["early_cells"] * cells,
        late_cells=cfg["late_cells"] * cells,
        final_gauge_increment=2.5,
    )
    raw = runner(command, settings)

    def block(start):
        return {k[len(start) :]: v for k, v in raw.items() if k.startswith(start)}

    edge = block("edge_")
    rows = []
    for quarter in ((0, 2) if grid == "oct_mesh" else range(4)):
        previous = None
        for level, cap in enumerate((0.00625, 0.003125)):
            prefix = f"branch{quarter}_{level}_"
            row = {
                name: block(prefix + name + "_")
                for name in (
                    "entry",
                    "exit",
                    "resolved_match",
                    "averaged_match",
                    "downstream",
                    "diag",
                )
            }
            statuses = {
                1: "first_marginal_sphere",
                2: "gaussian_chart_limit",
                3: "mass_or_orientation_limit",
                4: "numerical_residual_limit",
                5: "envelope_limit",
                6: "next_upward_drive",
                7: "unit_radius_limit",
                8: "one_time_unit",
                9: "charged_birth",
            }
            row["terminal_status"] = statuses[int(row["diag"]["terminal_code"])]
            for name in (
                "terminal",
                "first_bounce",
                "first_radius_maximum",
                "first_scalar_minimum",
                "first_scalar_maximum",
                "terminal_geom",
            ):
                left, right = block(prefix + name + "_left_"), block(
                    prefix + name + "_right_"
                )
                if left:
                    row[name] = dict(left=left, right=right)
            row["marker_geom"] = block(prefix + "marker_geom_")
            if not row["downstream"] or row["downstream"]["phi"] != 0.012:
                raise ValueError("Missing target")
            row.update(
                mesh=grid,
                phase_quarters=quarter,
                phase=quarter * math.pi / 2,
                step_mdelta=cap,
            )
            entry, exit, matched, final = [
                row[k] for k in ("entry", "exit", "averaged_match", "downstream")
            ]
            row["action_ratio"] = exit["action"] / entry["action"]
            angle = math.atan2(entry["chi_vel"], entry["mass"] * entry["chi"])
            if abs(math.remainder(angle - row["phase"], 2 * math.pi)) > 2e-14:
                raise ValueError("Resolved entry phase differs from selected phase")
            np.testing.assert_allclose(
                entry["chi_energy"], edge["chi_energy"], rtol=5e-14, atol=0.0
            )
            np.testing.assert_allclose(
                row["resolved_match"]["chi_energy"],
                matched["chi_energy"],
                rtol=5e-14,
                atol=0.0,
            )
            if not np.isclose(
                edge["action"], entry["action"], rtol=5e-14, atol=0.0
            ) or not np.isclose(
                matched["action"], final["action"], rtol=5e-14, atol=0.0
            ):
                raise ValueError("Broken action matching")
            if (
                abs(row["resolved_match"]["chi_pressure"])
                > 1e-12 * row["resolved_match"]["chi_energy"]
            ):
                raise ValueError("Nonzero pressure at matching")
            if previous:
                rel = abs(row["action_ratio"] / previous["action_ratio"] - 1.0)
                if rel > 1e-5 or abs(final["pi"] - previous["downstream"]["pi"]) > 1e-6:
                    raise ValueError("Microscopic step refinement failed")
                if row["terminal_status"] != previous["terminal_status"]:
                    raise ValueError("Terminal classification changed with phase step")
                fine_state = row["terminal"]["right"]
                coarse_state = previous["terminal"]["right"]
                # An event bracket may move by one accepted radial step.
                terminal_dt = fine_state["t"] - row["terminal"]["left"]["t"]
                if abs(fine_state["t"] - coarse_state["t"]) > 2 * max(
                    terminal_dt, 1e-8
                ):
                    raise ValueError(
                        "Terminal time changed under microscopic refinement"
                    )
                for field in ("a", "phi", "H", "pi"):
                    np.testing.assert_allclose(
                        fine_state[field], coarse_state[field], rtol=2e-5, atol=2e-6
                    )
                row["coarse_relative_action_change"] = rel
            previous = row
            rows.append(row)
            print(grid, quarter, cap, row["action_ratio"], final["pi"], flush=True)
    return dict(mesh=grid, edge=edge, branches=rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, default=HERE.parent.parent)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--only", choices=GRIDS, nargs="+")
    a = p.parse_args()
    grids = a.only or GRIDS
    if a.jobs < 1 or len(set(grids)) != len(grids):
        p.error("Positive jobs and distinct grids required")
    with tempfile.TemporaryDirectory(prefix="hdblast-recross-") as tmp:
        work = Path(tmp)
        context = build(a.research.resolve(), work)
        with ThreadPoolExecutor(a.jobs) as pool:
            rows = list(pool.map(lambda grid: solve(context, grid, work), grids))
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.output.parent) as tmp:
        f = Path(tmp) / "results.json"
        f.write_text(
            json.dumps({"rows": rows}, sort_keys=True, indent=2, allow_nan=False) + "\n"
        )
        f.replace(a.output)


if __name__ == "__main__":
    main()
