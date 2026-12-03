"""Cross the two radial resolutions while holding each phase's time-step ceiling fixed."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import runpy
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
EMITTER = "HDBLAST_POLARIZATION_EMITTER_20261203"
END = 2.15


def instrument(parent, research, work):
    driver, cfg, command, runner = parent["build"](research, work)
    if (cfg["early_cells"], cfg["late_cells"], cfg["remesh_time"]) != (24, 6, 0.08):
        raise ValueError("The inherited remesh settings changed")
    cpp = work / "scan.cpp"
    src = cpp.read_text()
    change = parent["replace_once"]
    src = change(
        src, "int late_cells = std::stoi(argv[8]);",
        """int late_cells = std::stoi(argv[8]);
    const double late_cfl = 4.0 * cfl * late_cells / cells;""",
    )
    src = change(src, "            dt0 = cfl * s.dx;",
                 """            dt0 = late_cfl * s.dx;
            out["late_ceiling"] = dt0;""")
    src = change(src, "        if (!transferred && t >= transfer_time",
                 """        if (steps == 0) out["early_ceiling"] = dt0;
        if (!transferred && t >= transfer_time""")
    src = change(src, "            int oldcells = cells;", """
            out["remesh_t"] = t;
            out["remesh_a"] = y[A_W];
            out["remesh_H"] = y[H];
            out["remesh_phi"] = y[PHI];
            out["remesh_pi"] = y[PI];
            out["remesh_wall_incident"] = y[SHELL_IN];
            int oldcells = cells;""")
    src = change(src, "        Values wnew = wall(y, y[s.index(0, I)]);", """
        if (!out.count("early_H") && t <= 0.04 && t + dt >= 0.04) {
            const double fraction = (0.04 - t) / dt;
            out["early_a"] = olda + fraction * (y[A_W] - olda);
            out["early_H"] = oldh + fraction * (y[H] - oldh);
            out["early_phi"] = oldphi + fraction * (y[PHI] - oldphi);
            out["early_pi"] = oldpi + fraction * (y[PI] - oldpi);
        }
        Values wnew = wall(y, y[s.index(0, I)]);""")
    cpp.write_text(src)
    include = research / parent["POLAR"] / "parent/parent/parent/prior/boost"
    subprocess.run(["g++", "-std=c++17", "-O3", "-I", str(include),
                    "-I", str(research / EMITTER / "live"), str(cpp), "-o", str(work / "scan")],
                   check=True)
    return driver, cfg, command, runner


def solve(parent, context, work, case):
    early, late, native = case
    driver, cfg, command, runner = context
    label = "native_cfl_control" if native else f"early{early}_late{late}"
    cfl = 0.04 if native else 0.04 * early / 48
    metrics = {}

    def observed(settings_and_command, amplitude, unused_mesh):
        run_cfg, emitter_command, run = settings_and_command
        settings = dict(run_cfg, dose=run_cfg["dose"] * amplitude**2, end=END, sample=0, final_gauge_increment=2.5,
                        early_cells=early, late_cells=late, cfl=cfl)
        raw = run(emitter_command, settings)
        if abs(raw["end_tau"] - END) > 1e-11 or raw["end_rest"] != 0:
            raise ValueError(f"{label} did not reach the common time without daughters")
        for prefix, keys in [("early", ["a", "H", "phi", "pi"]),
                             ("remesh", ["t", "a", "H", "phi", "pi", "wall_incident"])]:
            metrics[prefix] = {k: raw[f"{prefix}_{k}"] for k in keys}
        metrics["early"]["t"] = 0.04
        metrics.update(H=raw["end_H"], a=raw["end_radius"], phi=raw["end_phi"],
                       pi=raw["end_pi"], wall_incident=raw["wall_incident_proper_energy"],
                       end=raw["end_tau"], bounce_time=raw.get("bounce_tau"),
                       early_ceiling=raw["early_ceiling"], late_ceiling=raw["late_ceiling"],
                       remesh_mass_jump=raw["remesh_tube_mass_jump"],
                       remesh_radius_jump=raw["remesh_tube_radius_jump"])
        return {"status": "common_time", "birth": None, "common": None}

    # Keep the exact two-mode source preparation, all adaptive step caps, the
    # inherited radius bounds and the parent energy, moment and geometry checks.
    row = parent["solve"]((dict(driver, solve=observed), cfg, command, runner),
                          (label, (label, "two_mode", None)), work, None)
    diag = row["diagnostics"]
    return dict(label=label, early_cells=early, late_cells=late, early_cfl=cfl,
                late_cfl=4*cfl*late/early, initial_energy=row["U0"],
                source_residual=diag["source_balance_error"], friedmann_error=diag["friedmann_error"],
                **metrics)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, default=HERE.parents[1])
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if args.jobs < 1:
        p.error("--jobs must be positive")
    research = args.research.resolve()
    parent = runpy.run_path(str(research / EMITTER / "live/run.py"))
    cases = [(early, late, False) for early in (24, 48) for late in (6, 12)] + [(24, 6, True)]
    with tempfile.TemporaryDirectory(prefix="hdblast-remesh-cross-") as tmp:
        work = Path(tmp)
        context = instrument(parent, research, work)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(pool.map(lambda case: solve(parent, context, work, case), cases))
    for row in rows[:4]:
        if row["early_ceiling"] != rows[0]["early_ceiling"] or row["late_ceiling"] != rows[0]["late_ceiling"]:
            raise ValueError("Time-step ceilings differ in the matched cases")
    for left, right in ((rows[0], rows[1]), (rows[2], rows[3])):
        if left["early"] != right["early"] or left["remesh"] != right["remesh"]:
            raise ValueError("Late mesh changed an earlier state")
    archived = json.loads((research / EMITTER / "live/results.json").read_text())
    reference, = (row for row in archived["rows"] if row["label"] == "nominal_two_mode")
    if not math.isclose(rows[-1]["bounce_time"], reference["milestones"]["bounce_tau"],
                        rel_tol=1e-9, abs_tol=1e-11):
        raise ValueError("Native control failed to reproduce the prior bounce time")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({"rows": rows}, sort_keys=True, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
