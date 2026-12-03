"""Compare initially resting two-mode source displacements at fixed energy."""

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
PREVIOUS = "HDBLAST_CONTRACTING_CONTINUATION_20261203"


def preparations(k):
    norm = math.hypot(1.0, k)
    reflected = (1.0 - k * k) / (1.0 + k * k)
    opposite = 2 * k / (1.0 + k * k)
    return {
        "original": (1.0, 0.0),
        "reflected_plus": (reflected, opposite),
        "reflected_minus": (reflected, -opposite),
        "maximum_plus": (1 / norm, k / norm),
        "maximum_minus": (1 / norm, -k / norm),
    }


def build(research, work):
    parent = runpy.run_path(str(research / PREVIOUS / "live/run.py"))
    old, driver, cfg, original, runner = parent["build"](research, work)
    cpp = work / "scan.cpp"
    source = cpp.read_text()
    change = old["replace_once"]
    source = change(source, "if (argc != 42)", "if (argc != 44)")
    source = change(
        source,
        "    const double initial_q=y[SOURCE_Q];",
        """
    const double c1=std::stod(argv[42]), c2=std::stod(argv[43]);
    if (std::abs(c1*c1+c2*c2-1.) > 5.e-15)
        throw std::runtime_error("Source energy vector must have unit norm");
    const double source_scale=std::sqrt(2.*initial.r*source_sheet.initial_energy);
    y[SOURCE_Q]=c1*y[SOURCE_Q];
    y[SOURCE_Q2]=c2*source_scale/source_sheet.omega2;
    const double initial_q=y[SOURCE_Q], initial_q2=y[SOURCE_Q2];""",
    )
    source = change(
        source,
        "source_sheet.coupling2*y[SOURCE_Q2]",
        "source_sheet.coupling2*(y[SOURCE_Q2]-initial_q2)",
    )
    # Apply the inherited diagnostics at every accepted radial state, including
    # expanding branches that approach a geometric boundary outside radius 1.6.
    source = change(source, "steps % 32 == 0 || t < .025 || y[A_W]<1.6001", "true")
    source = change(
        source,
        "if (y[A_W]<1.6001) {\n                const int guard",
        "{\n                const int guard",
    )
    source = change(
        source,
        "        if(oldphi<prepare_phi && y[PHI]>=prepare_phi)",
        """        if(oldphi<.004 && y[PHI]>=.004)
            save_bracket(out,"barrier_entry",previous_mark,next);
        if(oldphi<.012 && y[PHI]>=.012)
            save_bracket(out,"barrier_exit",previous_mark,next);
        if(oldpi>0. && y[PI]<=0. && oldphi>.004)
            save_bracket(out,"first_scalar_turn",previous_mark,next);
        if(oldphi<prepare_phi+prepare_width && y[PHI]>=prepare_phi+prepare_width)
            save_bracket(out,"prepare_exit",previous_mark,next);
        if(oldphi<prepare_phi && y[PHI]>=prepare_phi)""",
    )
    cpp.write_text(source)
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-I",
            str(research / parent["POLAR"] / "parent/parent/parent/prior/boost"),
            "-I",
            str(research / parent["PREVIOUS"] / "live"),
            "-I",
            str(research / PREVIOUS / "live"),
            str(cpp),
            "-o",
            str(work / "scan"),
        ],
        check=True,
    )
    return parent, old, driver, cfg, original, runner


def selection():
    return [
        (grid, case)
        for grid in ("double_mesh", "quad_mesh", "oct_mesh")
        for case in preparations(1)
        if grid != "oct_mesh"
        or case in ("original", "reflected_plus", "reflected_minus")
    ]


def simulate(context, grid, case, work, traces, archive, angle=None):
    parent, old, driver, cfg, original, runner = context
    label = f"{grid}_{case}"
    omega = old["TWO_MODE_SCALE"]
    omega2 = 4 * omega
    g = old["TWO_MODE_G1"] * math.sqrt(omega)
    g2 = 3 * math.sqrt(omega)
    k = (g2 / omega2) / (g / omega)
    if angle is None:
        c1, c2 = preparations(k)[case]
    else:
        c1, c2 = math.cos(angle), math.sin(angle)
    binary = work / (label + ".bin")
    command = work / (label + ".sh")
    args = [3, omega, 0.0, binary, g, omega2, g2, old["ISOLATED_FLUENCE"], c1, c2]
    command.write_text(
        original.read_text().rstrip() + " " + shlex.join(list(map(str, args))) + "\n"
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
    try:
        raw = runner(command, settings)
    except subprocess.CalledProcessError as exc:
        raise RuntimeError(f"{label}: {exc.stderr}") from exc
    columns = old["COLUMNS"] + parent["EXTRA"]
    arr = np.fromfile(binary, dtype=np.float64).reshape(-1, len(columns))
    binary.unlink()
    history = dict(zip(columns, arr.T))
    if not np.isfinite(arr).all() or not np.all(np.diff(history["sigma"]) > 0):
        raise ValueError(f"Invalid source history: {label}")
    h = history
    first, second = omega * h["q"][0], omega2 * h["q2"][0]
    u1, u2 = first**2 / (2 * h["r"][0]), second**2 / (2 * h["r"][0])
    U = raw["source_U0"]
    np.testing.assert_allclose(
        [u1, u2, u1 + u2], [U * c1**2, U * c2**2, U], rtol=2e-15, atol=0
    )
    if h["p"][0] or h["p2"][0] or h["t"][0]:
        raise ValueError("Source was not released from rest at t=0")
    moment_error = h["moment"] + 0.5 * (
        g * (h["q"] - h["q"][0]) + g2 * (h["q2"] - h["q2"][0])
    )
    if max(abs(moment_error)) > 1e-10:
        raise ValueError(f"Source displacement identity failed for {label}")
    blocks = parent["block"]
    events = {
        key[4:-7]: {
            side: blocks(raw, key[:-6] + side + "_") for side in ("left", "right")
        }
        for key in raw
        if key.startswith("evt_") and key.endswith("_left_t")
    }
    if any("t" not in side for bracket in events.values() for side in bracket.values()):
        raise ValueError("Incomplete event bracket")
    guards = {
        1: "first_marginal_sphere",
        2: "gaussian_chart_limit",
        3: "mass_or_orientation_limit",
        4: "numerical_residual_limit",
        5: "envelope_scale_limit",
    }
    if raw.get("continuation_guard"):
        status = guards[raw["continuation_guard"]]
    elif raw.get("source_reentry_stop"):
        status = "neutral_drive_return"
    elif "birth" in events:
        status = "charged_birth"
    elif raw["stop_contraction_limit"]:
        status = "unit_radius_limit"
    elif raw["stop_turnaround"]:
        status = "parent_turnaround_limit"
    elif raw["stop_radius_limit"]:
        status = "upper_radius_limit"
    elif np.isclose(raw["end_tau"], 30.0):
        status = "time_limit"
    else:
        raise ValueError("Unknown terminal event")
    diagnostics = {
        key: raw[key]
        for key in (
            "min_lapse",
            "min_areal_radius",
            "min_radial_gradient_norm",
            "max_inward_radius_derivative",
            "min_bulk_mass",
            "friedmann_error",
            "sheet_balance_error",
            "source_balance_error",
            "source_moment_error",
            "oscillator_balance_error",
            "gas_balance_error",
            "driver_balance_error",
            "tube_radius_error",
            "surface_balance_error",
            "peak_phi",
            "peak_K",
            "min_wall_radius",
            "max_wall_radius",
            "end_source_energy",
            "end_transmitted",
            "end_expansion",
            "end_moment",
            "tube_incident_proper_energy",
            "tube_returned_proper_energy",
            "wall_incident_proper_energy",
            "wall_outgoing_proper_energy",
            "steps",
        )
    }
    for key in (
        "drive_begin_time",
        "handover_time",
        "handover_action",
        "opening_time",
        "handover_H_over_M",
    ):
        diagnostics[key] = raw.get(key)
    final = blocks(raw, "final_")
    row = dict(
        label=label,
        grid=grid,
        case=case,
        c1=c1,
        c2=c2,
        k=k,
        U0=U,
        source_r0=float(h["r"][0]),
        U1=u1,
        U2=u2,
        isolated_area_ratio=c1 + k * c2,
        status=status,
        final=final,
        events=events,
        diagnostics=diagnostics,
        end_geometry=blocks(raw, "end_geom_"),
    )
    if angle is not None:
        row["angle_radians"] = angle
    if raw.get("continuation_guard"):
        row["guard_geometry"] = {
            side: blocks(raw, "guard_" + side + "_") for side in ("left", "right")
        }
        for side, geo in row["guard_geometry"].items():
            r, u, rx = geo["r"], geo["u"], geo["rx"]
            geo["theta_plus"] = 3 * (u + rx) / r
            geo["theta_minus"] = 3 * (u - rx) / r
            np.testing.assert_allclose(
                geo["f_min"], rx * rx - u * u, rtol=0, atol=2e-13
            )
        if status == "first_marginal_sphere":
            left, right = row["guard_geometry"].values()
            if not (left["f_min"] > 0 >= right["f_min"]):
                raise ValueError("Missing marginal bracket")
    if case == "original":
        oldrow = archive[grid + "_two_mode"]
        if status != oldrow["status"]:
            raise ValueError("Original trajectory changed status")
        for name in ("t", "a", "H", "phi", "pi", "action", "D", "B", "X", "C", "R"):
            np.testing.assert_allclose(
                final[name], oldrow["final"][name], rtol=2e-10, atol=0
            )
    if (
        diagnostics["friedmann_error"] >= 1e-7
        or diagnostics["source_balance_error"] >= 1e-7
    ):
        raise ValueError(f"Unresolved energy constraints for {label}")
    if traces:
        with tempfile.TemporaryDirectory(dir=traces) as tmp:
            target = Path(tmp) / (label + ".npz")
            np.savez_compressed(
                target, **history, omega=omega, omega2=omega2, g=g, g2=g2, U0=U
            )
            target.replace(traces / target.name)
    print(
        label,
        status,
        final["t"],
        final["a"],
        diagnostics["peak_phi"],
        final["D"],
        flush=True,
    )
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--research", type=Path, default=HERE.parent.parent)
    p.add_argument("--traces", type=Path)
    p.add_argument("--output", type=Path, required=True)
    cases = {f"{grid}_{case}": (grid, case) for grid, case in selection()}
    p.add_argument("--only", choices=cases, nargs="+")
    args = p.parse_args()
    if args.jobs <= 0 or args.only and len(args.only) != len(set(args.only)):
        p.error("Specify positive workers and distinct run labels")
    research = args.research.resolve()
    archive = {
        r["label"]: r
        for r in json.loads((research / PREVIOUS / "live/results.json").read_bytes())[
            "rows"
        ]
    }
    if args.traces:
        args.traces.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="hdblast-interference-") as tmp:
        work = Path(tmp)
        context = build(research, work)
        with ThreadPoolExecutor(args.jobs) as pool:
            rows = list(
                pool.map(
                    lambda key: simulate(
                        context, *cases[key], work, args.traces, archive
                    ),
                    args.only or cases,
                )
            )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps({"rows": rows}, indent=2, sort_keys=True, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
