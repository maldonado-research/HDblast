"""Evolve an initially energized radiating polarization on the outer tube."""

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
BASELINE = "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"
POLAR = "HDBLAST_POLARIZATION_20261121"
# Each single-mode copy starts with the prior two-copy gross collar-directed energy.
INITIAL_ENERGY = 0.9780374424392836
# Rounded upstream moment match. These parameters stay fixed across the live runs.
TWO_MODE_SCALE = 1511.7043847258083
TWO_MODE_G1 = 1.7113123309262084
ISOLATED_FLUENCE = 0.0615
COLUMNS = (
    "t sigma r lapse h q p q2 p2 I O emitted returned transmitted load expansion moment "
    "a phi pi D wall_in wall_out wall_e wall_b K"
).split()


def replace_once(source, before, after):
    if source.count(before) != 1:
        raise ValueError(f"Upstream solver changed at {before!r}")
    return source.replace(before, after)


def build(research, work):
    """Inherit the historical wall, geometry, radial method and formation events."""
    driver = runpy.run_path(str(research / BASELINE / "launch/scan.py"))
    # Compare 4x vs 8x at matched radial time steps, and two step sizes at 4x.
    driver["METHODS"].update(oct_mesh=(0.5, 8), quad_half=(0.25, 4))
    cfg, original, runner = driver["assemble"](research / POLAR, work)
    cpp = work / "scan.cpp"
    source = cpp.read_text()
    source = replace_once(
        source,
        '#include "lookup.hpp"',
        '#include "lookup.hpp"\n#include "emitter.hpp"\nEmitter source_sheet;',
    )
    source = replace_once(
        source,
        "    COUNT\n};",
        "    SOURCE_Q, SOURCE_P, SOURCE_Q2, SOURCE_P2, SOURCE_FAR, SOURCE_LOAD, SOURCE_EXPANSION, SOURCE_MOMENT,\n    COUNT\n};",
    )
    source = replace_once(
        source,
        "double emitted = incoming(y[SU], dose, norm, stop), outgoing = 0.;",
        "double emitted = 0., outgoing = 0.;",
    )
    source = replace_once(
        source,
        "                    double right = cell + 1 == cells ? emitted",
        """                    if (cell + 1 == cells) {
                        emitted = source_sheet.prescribed ? incoming(y[SU],dose,norm,stop)
                                                         : source_sheet.incoming(geom[k].r, y[SOURCE_P], y[SOURCE_P2]);
                    }
                    double right = cell + 1 == cells ? emitted""",
    )
    source = replace_once(
        source,
        "        dy[SU] = g.n;",
        """        dy[SU] = g.n;
        const double E_tube = emitted + (source_sheet.shielded ? 0. : outgoing);
        const double q_source = y[SOURCE_Q], p_source = y[SOURCE_P];
        dy[SOURCE_Q] = g.n * r * p_source;
        dy[SOURCE_P] = g.n * (-source_sheet.omega * source_sheet.omega * q_source / r
                              + source_sheet.coupling * r * E_tube);
        const double q2 = y[SOURCE_Q2], p2 = y[SOURCE_P2];
        dy[SOURCE_Q2] = g.n * r * p2;
        dy[SOURCE_P2] = g.n * (-source_sheet.omega2 * source_sheet.omega2 * q2 / r
                               + source_sheet.coupling2 * r * E_tube);
        dy[SOURCE_EXPANSION] = 2.*g.n*(g.u/r)*(source_sheet.kinetic(r,p_source,p2)
                                                - source_sheet.potential(r,q_source,q2));
        dy[SOURCE_FAR] = 2.*g.n*r*r*r*E_tube*E_tube;
        dy[SOURCE_LOAD] = source_sheet.shielded ? 2.*g.n*r*r*r*outgoing*outgoing : 0.;
        dy[SOURCE_MOMENT] = g.n*r*r*emitted;""",
    )
    source = replace_once(source, "    if (argc != 34)", "    if (argc != 42)")
    source = replace_once(
        source,
        "    int cells = std::stoi(argv[1]);",
        """    source_sheet.prescribed = std::stoi(argv[34]) == 1;
    source_sheet.shielded = std::stoi(argv[34]) == 2;
    source_sheet.energy_from_fluence = std::stoi(argv[34]) == 3;
    source_sheet.omega = std::stod(argv[35]);
    source_sheet.coupling = std::stod(argv[38]);
    source_sheet.omega2 = std::stod(argv[39]);
    source_sheet.coupling2 = std::stod(argv[40]);
    const double isolated_fluence = std::stod(argv[41]);
    source_sheet.initial_energy = std::stod(argv[36]);
    std::ofstream source_trace(argv[37],std::ios::binary);
    if (!source_trace) throw std::runtime_error("Cannot open source trace");
    int cells = std::stoi(argv[1]);""",
    )
    source = replace_once(
        source,
        "    y[VOLUME] = initial.r;",
        """    y[VOLUME] = initial.r;
    if (source_sheet.energy_from_fluence) source_sheet.initial_energy = 2.*std::pow(initial.r,3)*isolated_fluence;
    y[SOURCE_Q] = source_sheet.initial_q(initial.r);
    const double initial_q=y[SOURCE_Q];
    double last_source_trace = -1.;
    auto write_source_trace = [&](double time,const Diag &z) {
        const double iw=y[s.index(0,I)];
        const Values w=wall(y,iw);
        const double row[] = {time,y[SU],z.r,z.n,z.u/z.r,y[SOURCE_Q],y[SOURCE_P],y[SOURCE_Q2],y[SOURCE_P2],
                              z.i,z.o,y[EMITTED],y[RETURNED],y[SOURCE_FAR],y[SOURCE_LOAD],y[SOURCE_EXPANSION],y[SOURCE_MOMENT],
                              y[A_W],y[PHI],y[PI],y[DAUGHTER_REST],iw,w.x-iw,w.x,w.b,w.k};
        source_trace.write(reinterpret_cast<const char*>(row),sizeof(row));
        if(!source_trace) throw std::runtime_error("Failed to record source trace");
        last_source_trace = y[SU];
    };""",
    )
    source = replace_once(
        source,
        "        s.rhs(y, dy, check ? &z : nullptr);",
        """        const bool trace_due = y[SU] <= .05 || y[SU] - last_source_trace >= (y[SU] <= .2 ? .0001 : .0005);
        s.rhs(y, dy, (check || trace_due) ? &z : nullptr);
        if (trace_due) write_source_trace(t,z);""",
    )
    source = replace_once(
        source,
        '            peak("friedmann_error", z.fried);',
        """            peak("friedmann_error", z.fried);
            if (!source_sheet.prescribed) {
                const double energy = source_sheet.kinetic(z.r,y[SOURCE_P],y[SOURCE_P2])+source_sheet.potential(z.r,y[SOURCE_Q],y[SOURCE_Q2]);
                peak("source_balance_error",2.*(energy-source_sheet.initial_energy)
                     +y[EMITTED]-y[RETURNED]+y[SOURCE_FAR]+y[SOURCE_LOAD]-y[SOURCE_EXPANSION]);
                peak("source_moment_error", y[SOURCE_MOMENT]+.5*(source_sheet.coupling*(y[SOURCE_Q]-initial_q)+source_sheet.coupling2*y[SOURCE_Q2]));
            }""",
    )
    source = replace_once(
        source,
        "        double dt = std::min(dt0, end - t);",
        """        double dt = std::min(dt0, end - t);
        const double max_omega = std::max(source_sheet.omega,source_sheet.omega2);
        if(max_omega>0.) dt=std::min(dt,.05/(max_omega*dy[SU]));""",
    )
    # Retain the averaged model's re-entry cutoff and report the first prohibited state.
    source = replace_once(
        source,
        '            throw std::runtime_error("Drive re-entry outside averaged model");',
        '            out["source_reentry_stop"] = 1.; t+=dt; break;',
    )
    source = replace_once(
        source,
        '    out["end_tau"] = t;',
        """    if (y[SU] != last_source_trace) write_source_trace(t,z);
    out["source_U0"]=source_sheet.initial_energy;
    out["end_source_q2"]=y[SOURCE_Q2]; out["end_source_p2"]=y[SOURCE_P2];
    out["end_source_q"]=y[SOURCE_Q]; out["end_source_p"]=y[SOURCE_P];
    out["end_source_energy"]=source_sheet.kinetic(z.r,y[SOURCE_P],y[SOURCE_P2])+source_sheet.potential(z.r,y[SOURCE_Q],y[SOURCE_Q2]);
    out["end_transmitted"]=y[SOURCE_FAR]; out["end_load"]=y[SOURCE_LOAD]; out["end_expansion"]=y[SOURCE_EXPANSION]; out["end_moment"]=y[SOURCE_MOMENT];
    out["end_tau"] = t;""",
    )
    cpp.write_text(source)
    prior = research / POLAR / "parent/parent/parent/prior"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-I",
            str(prior / "boost"),
            "-I",
            str(HERE),
            str(cpp),
            "-o",
            str(work / "scan"),
        ],
        check=True,
    )
    return driver, cfg, original, runner


def selection():
    cases = {
        "nominal_prescribed": ("nominal", "prescribed", 0.0),
        "nominal_empty": ("nominal", "empty", 1.0),
    }
    for mesh in ("nominal", "double_mesh", "quad_mesh"):
        for tag, scale in (("0p5", 0.5), ("1", 1.0), ("2", 2.0)):
            cases[f"{mesh}_w{tag}"] = (mesh, "oscillator", scale)
    for mesh in ("nominal", "double_mesh", "quad_mesh"):
        cases[f"{mesh}_shielded"] = (mesh, "shielded", 1.0)
        cases[f"{mesh}_two_mode"] = (mesh, "two_mode", None)
    for mesh in ("quad_half", "oct_mesh"):
        cases[f"{mesh}_two_mode"] = (mesh, "two_mode", None)
    cases["double_mesh_two_mode_equal_u0"] = ("double_mesh", "two_mode_equal_u0", None)
    cases["half_step_w1"] = ("half_step", "oscillator", 1.0)
    return cases


def solve(context, case, work, traces):
    driver, cfg, original, runner = context
    label, (mesh, preparation, scale) = case
    equal_u0 = preparation == "two_mode_equal_u0"
    mode = "two_mode" if equal_u0 else preparation
    energy = INITIAL_ENERGY if equal_u0 or mode in ("oscillator", "shielded") else 0.0
    if mode == "two_mode":
        omega = TWO_MODE_SCALE
        g1 = math.sqrt(omega) * TWO_MODE_G1
        omega2, g2 = 4 * omega, 3 * math.sqrt(omega)
    else:
        omega = scale / cfg["depth"]
        g1 = 2 * math.sqrt(omega)
        omega2, g2 = 0.0, 0.0
    binary = work / (label + ".bin")
    command = work / (label + ".sh")
    command.write_text(
        original.read_text().rstrip()
        + " "
        + shlex.join(
            [
                str(
                    {
                        "prescribed": 1,
                        "shielded": 2,
                        "two_mode": 3,
                        "two_mode_equal_u0": 4,
                    }.get(preparation, 0)
                ),
                repr(omega),
                repr(energy),
                str(binary),
                repr(g1),
                repr(omega2),
                repr(g2),
                repr(ISOLATED_FLUENCE),
            ]
        )
        + "\n"
    )
    command.chmod(0o700)
    raw = {}

    def observe(executable, settings):
        raw.update(runner(executable, settings))
        return raw

    try:
        row = driver["solve"]((cfg, command, observe), 1.0, mesh)
    except ValueError as exc:
        if (
            raw.get("source_reentry_stop") != 1.0
            or str(exc) != "Unexplained termination"
        ):
            raise
        row = {
            "status": "averaged_drive_reentry_failure",
            "birth": None,
            "common": None,
        }
        if "birth_left_t" in raw:
            raise ValueError("Unregistered first formation before reentry")
    if not raw:
        raise ValueError(f"Solver stopped without a final state: {label} {row}")
    energy = raw["source_U0"]
    row.update(
        label=label,
        mesh=mesh,
        mode=mode,
        omega=omega,
        g=g1,
        omega2=omega2,
        g2=g2,
        U0=energy,
        omega_depth=omega * cfg["depth"],
    )
    if equal_u0:
        row["initial_energy_control"] = "one_mode_U0"
        if energy != INITIAL_ENERGY:
            raise ValueError("Two-mode equal-energy preparation changed")
    data = np.fromfile(binary, dtype=np.float64).reshape(-1, len(COLUMNS))
    if (
        not len(data)
        or not np.all(np.isfinite(data))
        or not np.all(np.diff(data[:, 1]) > 0)
    ):
        raise ValueError(f"Incomplete source trajectory for {label}")
    history = dict(zip(COLUMNS, data.T))
    keys = (
        "end_tau",
        "tube_proper_time",
        "end_radius",
        "end_tube_radius",
        "end_phi",
        "end_pi",
        "peak_phi",
        "end_rest",
        "min_lapse",
        "friedmann_error",
        "sheet_balance_error",
        "driver_balance_error",
        "tube_radius_error",
        "remesh_tube_radius_jump",
        "min_areal_radius",
        "min_radial_gradient_norm",
        "end_source_q",
        "end_source_p",
        "end_source_q2",
        "end_source_p2",
        "end_source_energy",
        "end_parent_osc_density",
        "end_chi_drive_work",
        "end_transmitted",
        "end_load",
        "end_expansion",
        "end_moment",
        "tube_incident_proper_energy",
        "tube_returned_proper_energy",
        "wall_incident_proper_energy",
        "wall_outgoing_proper_energy",
        "steps",
    )
    row["diagnostics"] = {k: raw[k] for k in keys}
    row.setdefault("milestones", {}).update(
        {
            k: raw.get(k)
            for k in (
                "drive_begin_time",
                "drive_end_time",
                "handover_time",
                "handover_action",
                "handover_H_over_M",
                "before_mass_time",
                "opening_time",
            )
        }
    )
    if mode != "prescribed":
        row["diagnostics"].update(
            {k: raw[k] for k in ("source_balance_error", "source_moment_error")}
        )
    if (
        raw["friedmann_error"] >= 1e-7
        or raw["min_areal_radius"] <= 0.0
        or raw["min_lapse"] <= 0.0
    ):
        raise ValueError(f"Inherited geometry check failed for {label}")
    if mode != "prescribed":
        volume_energy = (
            history["r"] * (history["p"] ** 2 + history["p2"] ** 2)
            + (omega**2 * history["q"] ** 2 + omega2**2 * history["q2"] ** 2)
            / history["r"]
        ) / 2
        residual = (
            2 * (volume_energy - energy)
            + history["emitted"]
            - history["returned"]
            + history["transmitted"]
            + history["load"]
            - history["expansion"]
        )
        moment_residual = history["moment"] + 0.5 * row["g"] * (
            history["q"] - history["q"][0]
        )
        moment_residual += 0.5 * g2 * (history["q2"] - history["q2"][0])
        if max(np.abs(residual).max(), raw["source_balance_error"]) > 1.0e-7:
            raise ValueError(f"Source energy ledger did not close for {label}")
        if max(np.abs(moment_residual).max(), raw["source_moment_error"]) > 1.0e-10:
            raise ValueError(
                f"Signed moment and source displacement disagree for {label}"
            )
    if raw.get("source_reentry_stop"):
        row["status"] = "averaged_drive_reentry_failure"
    if traces is not None:
        with tempfile.TemporaryDirectory(dir=traces) as temp:
            target = Path(temp) / (label + ".npz")
            np.savez_compressed(
                target, **history, omega=omega, g=g1, omega2=omega2, g2=g2, U0=energy
            )
            target.replace(traces / target.name)
    print(
        label,
        row["status"],
        raw["end_tau"],
        raw["peak_phi"],
        raw.get("source_balance_error"),
        raw["tube_incident_proper_energy"],
        flush=True,
    )
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, default=HERE.parent.parent)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--traces", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--only", nargs="+", choices=selection())
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("Positive job count required")
    if args.traces is not None:
        args.traces.mkdir(parents=True, exist_ok=True)
    registered = selection()
    labels = args.only or tuple(registered)
    if len(set(labels)) != len(labels):
        parser.error("Each selected run must have a distinct label")
    with tempfile.TemporaryDirectory(prefix="hdblast-polarization-radiator-") as temp:
        work = Path(temp)
        context = build(args.research.resolve(), work)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            rows = list(
                pool.map(
                    lambda label: solve(
                        context, (label, registered[label]), work, args.traces
                    ),
                    labels,
                )
            )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as temp:
        target = Path(temp) / "results.json"
        target.write_text(
            json.dumps({"rows": rows}, indent=2, sort_keys=True, allow_nan=False) + "\n"
        )
        target.replace(args.output)


if __name__ == "__main__":
    main()
