"""Change only emitter duration and calibrate the emitted energy on the evolving tube."""

import argparse
import re
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import shlex
import subprocess
import tempfile

import numpy as np

STUDY = Path(__file__).resolve().parents[1]
BASELINE = "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"
POLAR = "HDBLAST_POLARIZATION_20261121"
SOURCE_WIDTH = 0.001
DARK_END = 0.014


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"Expected one occurrence of {old!r}")
    return source.replace(old, new)


def build(research, work):
    prior = research / POLAR / "parent/parent/parent/prior"
    base = runpy.run_path(str(research / BASELINE / "launch/scan.py"))
    # The existing builder registers energy, common-time and formation checks.
    base["build"](prior, work)
    path = work / "scan.cpp"
    code = path.read_text()
    code = replace_once(
        code,
        "double incoming(double tau, double dose, double norm, double stop) {",
        """static double duration_ratio=1., source_onset=0.;
double incoming(double tau, double dose, double norm, double stop) {
    const double pulse_width=width*duration_ratio;""",
    )
    code = replace_once(
        code, "double s = tau / width;", "double s = (tau-source_onset)/pulse_width;"
    )
    code = replace_once(
        code,
        "std::sqrt(dose / width * logistic(z))",
        "std::sqrt(dose / pulse_width * logistic(z))",
    )
    code = replace_once(
        code,
        "    int cells = std::stoi(argv[1]);",
        """    duration_ratio=std::stod(argv[argc-3]);
    source_onset=std::stod(argv[argc-2]);
    if(duration_ratio<=0. || source_onset<0.) throw std::runtime_error("Invalid source interval");
    std::ofstream source_record(argv[argc-1],std::ios::binary);
    if(!source_record) throw std::runtime_error("Could not open emitter telemetry");
    int cells = std::stoi(argv[1]);""",
    )
    # All historical command-line checks still see their original caller count.
    code, count = re.subn(
        r"if \(argc != (\d+)\)",
        lambda m: "if (argc != " + str(int(m[1]) + 3) + ")",
        code,
        count=1,
    )
    if count != 1:
        raise ValueError("Missing inherited argument count")
    code = replace_once(
        code,
        "        const Mark left=mark(t,previous_wall);",
        """        const Mark left=mark(t,previous_wall);
        const double left_tube_time=y[SU];
        if(y[SU]<=.012) {
            const double record[]={t,y[SU],y[VOLUME],incoming(y[SU],dose,norm,stop),y[EMITTED],
                y[A_W],y[H],y[PHI],y[PI],y[s.index(0,I)],previous_wall.x,y[WAVE_TO_SHEET],
                y[SCALAR_TO_SHEET]};
            source_record.write((const char*)record,sizeof(record));
        }""",
    )
    code = replace_once(
        code,
        'store("birth_left",left); store("birth_right",mark(t+dt,wnew)); found_birth=true;',
        """store("birth_left",left); store("birth_right",mark(t+dt,wnew)); found_birth=true;
            out["birth_left_tube_time"]=left_tube_time;
            out["birth_right_tube_time"]=y[SU];""",
    )
    code = replace_once(
        code,
        '    out["end_tau"] = t;',
        """    out["end_tau"] = t;
    out["end_source_clock"]=y[SU];
    out["end_pi"]=y[PI];""",
    )
    recorder = runpy.run_path(str(STUDY / "mechanism/recorder.py"))
    path.write_text(recorder["instrument"](code))
    exe = work / "source"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-I",
            str(prior / "boost"),
            str(path),
            "-o",
            str(exe),
        ],
        check=True,
    )
    marker = json.loads(
        (research / POLAR / "parent/parent/history/markers.json").read_text()
    )
    cfg = json.loads((prior / "prior/envelope/ENVELOPE.json").read_text())[
        "parameters"
    ]["mass_4e12"]
    args = ["2", str(marker["action"]), str(prior / "boost/BOOST_TABLE.dat"), "1"]
    joined = runpy.run_path(str(prior / "prior/coupled/joined.py"))
    return base, joined, cfg, args, exe


def key(amplitude, width, mesh, onset=0.0):
    tag = format(width, ".8f").rstrip("0").rstrip(".").replace(".", "p")
    return f"a{round(amplitude*1000)}_w{tag}_{mesh}" + ("_centered" if onset else "")


def wrapper(exe, suffix, width, onset, folder, *, mechanism=False):
    script = folder / "invoke"
    record = folder / "clock.bin"
    final = [*suffix, repr(float(width)), repr(float(onset)), str(record)]
    prefix = (
        "#!/bin/sh\nHDBLAST_PREP_HISTORY="
        + shlex.quote(str(folder / "mechanism.bin"))
        + " "
        if mechanism
        else "#!/bin/sh\nunset HDBLAST_PREP_HISTORY\n"
    )
    script.write_text(
        prefix + "exec " + shlex.quote(str(exe)) + ' "$@" ' + shlex.join(final) + "\n"
    )
    script.chmod(0o755)
    return script, record


def run_case(
    inputs, work, amplitude, width, mesh, centroid_target, target, traces, references
):
    base, joined, cfg, suffix, exe = inputs
    tag = key(amplitude, width, mesh, centroid_target or 0.0)
    folder = work / tag
    folder.mkdir()
    onset = 0.0
    cfl, scale = base["METHODS"][mesh]

    def settings(ampl, end):
        return dict(
            cfg,
            dose=cfg["dose"] * ampl**2,
            end=end,
            sample=0,
            cfl=cfg["cfl"] * cfl,
            early_cells=cfg["early_cells"] * scale,
            late_cells=cfg["late_cells"] * scale,
            final_gauge_increment=2.5,
        )

    calibrated = amplitude
    log = []
    for _ in range(10):
        cmd, record = wrapper(exe, suffix, width, onset, folder)
        short = joined["run"](cmd, settings(calibrated, DARK_END))
        energy = short["tube_incident_proper_energy"]
        mismatch = energy / target - 1.0
        raw = np.fromfile(record).reshape(-1, 13)
        _, sigma, r, inc, *_ = raw.T
        source_weight = 2 * r**3 * inc**2
        centroid = np.trapezoid(sigma * source_weight, sigma) / np.trapezoid(
            source_weight, sigma
        )
        clock_update = 0.0 if centroid_target is None else centroid_target - centroid
        log.append(
            dict(
                amplitude=calibrated,
                onset=onset,
                emitted=energy,
                centroid=float(centroid),
            )
        )
        if abs(mismatch) < 3e-13 and abs(clock_update) < 3e-15:
            break
        calibrated *= np.sqrt(target / energy)
        onset = max(0.0, onset + clock_update)
    else:
        raise RuntimeError(("Unconverged source energy", tag, log))
    if (
        short["tube_proper_time"]
        <= onset + SOURCE_WIDTH * width * joined["waveform_constants"]()[1]
    ):
        raise ValueError("Source still active at calibration endpoint")
    cmd, record = wrapper(exe, suffix, width, onset, folder, mechanism=bool(traces))
    try:
        result = joined["run"](cmd, settings(calibrated, 30.0))
    except subprocess.CalledProcessError as exc:
        raise RuntimeError((tag, exc.stderr[-1200:])) from exc
    full_energy = result["tube_incident_proper_energy"]
    if abs(full_energy / target - 1) > 8e-13:
        raise ValueError(("Energy changed in production run", tag, full_energy, target))
    raw = np.fromfile(record).reshape(-1, 13)
    t, sigma, r, inc, emitted, a, H, phi, pi, wall_in, wall_e, wall_flux, pump = raw.T
    if (
        sigma[0] != 0
        or np.any(np.diff(sigma) <= 0)
        or not np.all(np.isfinite(raw))
        or abs(emitted[-1] / full_energy - 1) > 3e-14
        or inc[-1] != 0
    ):
        raise ValueError("Incomplete source telemetry")
    norm, stop = joined["waveform_constants"]()
    if traces:
        names = runpy.run_path(str(STUDY / "mechanism/recorder.py"))["NAMES"]
        scalar = np.fromfile(folder / "mechanism.bin").reshape(-1, len(names))
        np.savez_compressed(traces / (tag + ".mechanism.npz"), data=scalar)
        np.savez_compressed(
            traces / (tag + ".npz"),
            t=t,
            sigma=sigma,
            radius=r,
            incident=inc,
            emitted=emitted,
            shell_radius=a,
            shell_H=H,
            phi=phi,
            pi=pi,
            wall_in=wall_in,
            wall_e=wall_e,
            wall_flux_a4=wall_flux,
            scalar_to_wall_a4=pump,
            dose=settings(calibrated, 30.0)["dose"],
            norm=norm,
            shape_stop=stop,
            duration=SOURCE_WIDTH * width,
            onset=onset,
        )
    birth = None

    def output_mark(prefix):
        z = {k: result[f"{prefix}_{k}"] for k in base["KEYS"]}
        z["field_density"] = 0.5 * z["K"] * (z["electric"] ** 2 + z["magnetic"] ** 2)
        z["proper_field_energy"] = z["field"] / z["a"]
        np.testing.assert_allclose(
            z["field_density"], z["field"] / z["a"] ** 4, rtol=4e-14, atol=1e-24
        )
        if abs(z["field"] - z["net"] - z["pump"] + z["work"]) > 1e-4 * max(
            1, z["field"]
        ):
            raise ValueError(("Axial field energy ledger failed to close", tag, prefix))
        return z

    if "birth_left_t" in result:
        birth = {edge: output_mark("birth_" + edge) for edge in ["left", "right"]}
        for edge in birth:
            birth[edge]["source_clock"] = result[f"birth_{edge}_tube_time"]
        if (
            birth["left"]["D"] != 0
            or birth["right"]["D"] <= 0
            or birth["left"]["t"] >= birth["right"]["t"]
        ):
            raise ValueError("Invalid birth crossing")
    common = None
    if "common_left_t" in result:
        z0, z1 = output_mark("common_left"), output_mark("common_right")
        f = (base["COMMON"] - z0["t"]) / (z1["t"] - z0["t"])
        if not 0 <= f <= 1:
            raise ValueError(("Unbracketed common clock", tag))
        common = {k: float((1 - f) * z0[k] + f * z1[k]) for k in z0}
    if birth and common:
        reason = "formation_and_common_time"
    elif result["stop_radius_limit"]:
        reason = "upper_radius_limit"
    elif result["stop_contraction_limit"]:
        reason = "lower_radius_limit"
    elif result["stop_turnaround"]:
        reason = "turnaround"
    elif abs(result["end_tau"] - 30.0) < 1e-9:
        reason = "time_limit"
    else:
        raise ValueError(("Unknown exit", tag, result["end_tau"]))
    if (
        result["friedmann_error"] > 1e-7
        or result["min_lapse"] <= 0
        or result["min_areal_radius"] <= 0
    ):
        raise ValueError(("Invalid geometry", tag))
    centroid = np.trapezoid(sigma * (2 * r**3 * inc**2), sigma) / np.trapezoid(
        2 * r**3 * inc**2, sigma
    )
    out = dict(
        label=tag,
        budget_amplitude=amplitude,
        width_factor=width,
        mesh=mesh,
        onset=onset,
        source_duration=SOURCE_WIDTH * width * stop,
        calibrated_amplitude=calibrated,
        proper_energy_target=target,
        emitted_proper_energy=full_energy,
        source_proper_energy_centroid=float(centroid),
        source_centroid_target=centroid_target,
        protocol="matched_centroid" if centroid_target is not None else "common_onset",
        calibration=log,
        birth=birth,
        common=common,
        status=reason,
        end_time=result["end_tau"],
        end_radius=result["end_radius"],
        end_phi=result["end_phi"],
        end_pi=result["end_pi"],
        peak_phi=result["peak_phi"],
        milestones={
            k: result.get(k)
            for k in (
                "prepare_time",
                "exit_tau",
                "exit_complete_tau",
                "maximum_tau",
                "bounce_tau",
            )
        },
        friedmann_error=result["friedmann_error"],
        min_lapse=result["min_lapse"],
    )
    if width == 1 and onset == 0 and (amplitude, mesh) in references:
        ref = references[(amplitude, mesh)]["birth"]["left"]
        if not np.allclose(
            [birth["left"][k] for k in ("t", "a", "field")],
            [ref[k] for k in ("t", "a", "field")],
            rtol=5e-12,
            atol=1e-12,
        ):
            raise ValueError(("Old benchmark differs", tag))
    print(
        tag,
        reason,
        birth
        and (birth["left"]["t"], birth["left"]["a"], birth["left"]["field_density"]),
        out["peak_phi"],
        flush=True,
    )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, default=STUDY.parent)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--traces", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument(
        "--meshes",
        nargs="+",
        choices=["nominal", "half_step", "double_mesh", "quad_mesh"],
        default=["nominal", "double_mesh", "quad_mesh", "half_step"],
    )
    parser.add_argument(
        "--widths", nargs="+", type=float, default=[0.99, 0.999, 1.0, 1.001, 1.01]
    )
    parser.add_argument(
        "--budgets", nargs="+", type=float, choices=[1.0, 1.001], default=[1.0, 1.001]
    )
    parser.add_argument(
        "--onset-only",
        action="store_true",
        help="Omit the secondary matched-centroid experiment",
    )
    args = parser.parse_args()
    if args.jobs < 1 or any(
        not np.isfinite(width) or width <= 0 for width in args.widths
    ):
        parser.error("Job count and source widths must be positive")
    research = args.research.resolve()
    prior = json.loads((research / BASELINE / "launch/results.json").read_text())
    refs = {
        (r["amplitude"], r["mesh"]): r
        for r in prior
        if r["final_gauge_increment"] == 2.5 and r.get("birth")
    }
    if args.traces:
        args.traces.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix="hdblast-source-duration-") as tmp:
        work = Path(tmp)
        ctx = build(research, work)
        tasks = [
            (a, w, m, None)
            for m in args.meshes
            for a in args.budgets
            for w in args.widths
            if m != "half_step" or w in (0.99, 1.0, 1.01)
        ]

        def solve(item):
            a, w, m, centroid = item
            target = refs[a, m]["birth"]["left"]["emitted"]
            return run_case(ctx, work, a, w, m, centroid, target, args.traces, refs)

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(pool.map(solve, tasks))
            if not args.onset_only:
                # Each reference emits on the original zero-onset clock. Delaying
                # shorter pulses keeps their entire compact support after time zero.
                references = [
                    r for r in rows if r["mesh"] in ("double_mesh", "quad_mesh")
                ]
                shifted = []
                for reference_width, widths in [(1.01, (0.99, 1.0)), (1.0, (0.999,))]:
                    shifted.extend(
                        (
                            r["budget_amplitude"],
                            width,
                            r["mesh"],
                            r["source_proper_energy_centroid"],
                        )
                        for r in references
                        if r["width_factor"] == reference_width
                        for width in widths
                        if width in args.widths
                    )
                rows.extend(pool.map(solve, shifted))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(
            dict(common_time=ctx[0]["COMMON"], rows=rows),
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
