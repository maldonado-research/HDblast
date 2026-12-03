"""Find adjacent differently classified source directions using only the first scalar barrier."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import runpy
import shlex
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
TOLERANCE = 0.003


def build(research, work):
    launch = runpy.run_path(str(HERE.parent / "runs/run.py"))
    parent, old, driver, cfg, original, runner = launch["build"](research, work)
    cpp = work / "scan.cpp"
    source = old["replace_once"](
        cpp.read_text(),
        "        if(oldphi<prepare_phi+prepare_width && y[PHI]>=prepare_phi+prepare_width)",
        """        if (out.count("evt_barrier_exit_left_t") || out.count("evt_first_scalar_turn_left_t"))
            break;
        if(oldphi<prepare_phi+prepare_width && y[PHI]>=prepare_phi+prepare_width)""",
    )
    cpp.write_text(source)
    includes = [
        research / parent["POLAR"] / "parent/parent/parent/prior/boost",
        research / parent["PREVIOUS"] / "live",
        research / launch["PREVIOUS"] / "live",
    ]
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            *(f"-I{p}" for p in includes),
            str(cpp),
            "-o",
            str(work / "scan"),
        ],
        check=True,
    )
    return old, driver, cfg, original, runner


def measure(context, work, grid, angle):
    old, driver, cfg, original, runner = context
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        directory = Path(tmp)
        path = directory / "launch.sh"
        omega = old["TWO_MODE_SCALE"]
        args = [
            3,
            omega,
            0.0,
            directory / "trace.bin",
            math.sqrt(omega) * old["TWO_MODE_G1"],
            4 * omega,
            3 * math.sqrt(omega),
            old["ISOLATED_FLUENCE"],
            math.cos(angle),
            math.sin(angle),
        ]
        path.write_text(
            original.read_text().rstrip()
            + " "
            + shlex.join(list(map(str, args)))
            + "\n"
        )
        path.chmod(0o700)
        factor, cells = driver["METHODS"][grid]
        settings = dict(
            cfg,
            end=1.0,
            sample=0,
            cfl=cfg["cfl"] * factor,
            early_cells=cfg["early_cells"] * cells,
            late_cells=cfg["late_cells"] * cells,
            final_gauge_increment=2.5,
        )
        raw = runner(path, settings)
    success = "evt_barrier_exit_left_t" in raw
    turn = "evt_first_scalar_turn_left_t" in raw
    if (
        success == turn
        or "evt_barrier_entry_left_t" not in raw
        or raw.get("continuation_guard")
        or raw["friedmann_error"] >= 1e-7
        or raw["source_balance_error"] >= 1e-7
        or raw["end_geom_f_min"] <= 0
        or raw["end_geom_lapse_min"] <= 0
        or raw["end_geom_bulk_mass_min"] <= 0
    ):
        raise ValueError(
            f"Missing a unique, valid first-ascent outcome at {grid} {angle}"
        )
    event = "barrier_exit" if success else "first_scalar_turn"
    bracket = {
        side: {name: raw[f"evt_{event}_{side}_{name}"] for name in ("t", "phi", "pi")}
        for side in ("left", "right")
    }
    left, right = bracket["left"], bracket["right"]
    if success:
        if not left["phi"] < 0.012 <= right["phi"]:
            raise ValueError("The reported crossing does not bracket the barrier top")
    elif not (left["pi"] > 0 >= right["pi"] and max(left["phi"], right["phi"]) < 0.012):
        raise ValueError("The first turn must be below the top")
    return dict(angle=angle, crossed=success, event=bracket)


def search(context, work, grid, sign, cache, coarse=None):
    limit = math.atan(0.75 / context[0]["TWO_MODE_G1"])

    def evaluate(magnitude):
        angle = sign * magnitude
        if angle not in cache:
            cache[angle] = measure(context, work, grid, angle)
        return cache[angle]["crossed"]

    if coarse is None:
        lower, upper = 0.0, limit
    else:
        lower, upper = sorted(abs(coarse[k]) for k in ("crossed_angle", "turned_angle"))
        # The inherited endpoints are always tried, even if one no longer classifies as before.
        at_lower, at_upper = evaluate(lower), evaluate(upper)
        if not at_lower:
            step = upper - lower
            while not evaluate(lower) and lower > 0:
                lower = max(0.0, lower - step)
                step *= 2
        if at_upper:
            step = abs(coarse["turned_angle"] - coarse["crossed_angle"])
            while evaluate(upper) and upper < limit:
                upper = min(limit, upper + step)
                step *= 2
    if not evaluate(lower) or evaluate(upper):
        raise ValueError(f"Opposite outcomes not established on {grid} ({sign:+d})")
    while upper - lower > TOLERANCE:
        mid = (upper + lower) / 2
        if evaluate(mid):
            lower = mid
        else:
            upper = mid
    return dict(crossed_angle=sign * lower, turned_angle=sign * upper)


def run_grid(context, work, grid, coarse=None):
    cache = {}
    boundaries = {}
    for side, sign in (("negative", -1), ("positive", 1)):
        boundaries[side] = search(
            context,
            work,
            grid,
            sign,
            cache,
            coarse["boundaries"][side] if coarse else None,
        )
    return dict(boundaries=boundaries, trials=[cache[k] for k in sorted(cache)])


def holdouts(boundaries):
    mids = {
        side: 0.5 * (b["crossed_angle"] + b["turned_angle"])
        for side, b in boundaries.items()
    }
    choices = {"half_" + side: 0.5 * value for side, value in mids.items()}
    center = 0.5 * (mids["negative"] + mids["positive"])
    if all(abs(center - value) > TOLERANCE for value in [0.0, *choices.values()]):
        choices["center"] = center
    return choices


def matched_pair(context, work, grid, boundaries):
    # Chosen after fourfold bisection, before evolving either sign at this angle.
    magnitudes = [
        0.5 * abs(b["crossed_angle"] + b["turned_angle"]) for b in boundaries.values()
    ]
    angle = sum(magnitudes) / 2
    return {
        name: measure(context, work, grid, sign * angle)
        for name, sign in (("negative", -1), ("positive", 1))
    }


def write(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument(
        "--fourfold-output",
        type=Path,
        help="Optional interim record of the held-out choices",
    )
    p.add_argument("--jobs", type=int, default=2)
    args = p.parse_args()
    if args.jobs < 1:
        p.error("--jobs must be positive")
    with tempfile.TemporaryDirectory(prefix="hdblast-early-barrier-") as tmp:
        work = Path(tmp)
        context = build(HERE.parent.parent, work)
        with ThreadPoolExecutor(max_workers=min(2, args.jobs)) as pool:
            q = pool.submit(run_grid, context, work, "quad_mesh")
            d = pool.submit(run_grid, context, work, "double_mesh")
            quad = q.result()
            angles = holdouts(quad["boundaries"])
            print("Fourfold registered angles", angles, flush=True)
            if args.fourfold_output:
                write(
                    args.fourfold_output, dict(quad_mesh=quad, selected_angles=angles)
                )
            fine_task = pool.submit(run_grid, context, work, "oct_mesh", quad)
            pair_tasks = {
                g: pool.submit(matched_pair, context, work, g, quad["boundaries"])
                for g in ("quad_mesh", "oct_mesh")
            }
            double = d.result()
            octuple = fine_task.result()
            pair = {g: task.result() for g, task in pair_tasks.items()}
    write(
        args.output,
        dict(
            tolerance_radians=TOLERANCE,
            matched_sign_test=pair,
            selected_angles=angles,
            meshes=dict(double_mesh=double, quad_mesh=quad, oct_mesh=octuple),
        ),
    )


if __name__ == "__main__":
    main()
