"""Continue the registered source until its first matter or geometry boundary."""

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
PREVIOUS = "HDBLAST_POLARIZATION_EMITTER_20261203"
POLAR = "HDBLAST_POLARIZATION_20261121"
CASES = (
    "double_mesh_two_mode",
    "quad_mesh_two_mode",
    "quad_half_two_mode",
    "oct_mesh_two_mode",
    "nominal_empty",
)
EXTRA = "H mu acc wall_energy wall_pressure r_min lapse_min f_min rx_max bulk_mass_min mu_tube parent_action parent_mass active R4 K4 f_node_r f_node_u f_node_rx dk dV gamma ddphi parent_force chi chi_vel local_position".split()


def build(research, work):
    base = research / PREVIOUS / "live"
    old = runpy.run_path(str(base / "run.py"))
    driver, cfg, original, runner = old["build"](research, work)
    cpp = work / "scan.cpp"
    s = cpp.read_text()
    change = old["replace_once"]
    s = change(
        s,
        "int main(int argc, char **argv) {",
        '#include "events.hpp"\nint main(int argc, char **argv) {',
    )
    s = change(
        s,
        "    double r, u, n, mass, i, o, minmass =",
        "    double f_node_r=0., f_node_u=0., f_node_rx=0.;\n    double r, u, n, mass, i, o, minmass =",
    )
    s = change(
        s,
        "                    diag->minf = std::min(diag->minf, z.rx * z.rx - z.u * z.u);",
        """                    const double norm=z.rx*z.rx-z.u*z.u;
                    if(norm<diag->minf) {
                        diag->minf=norm; diag->f_node_r=z.r; diag->f_node_u=z.u; diag->f_node_rx=z.rx;
                    }""",
    )
    s = change(
        s,
        "        const double row[] = {time,",
        "        const auto m=shell_state(time,y,w);\n        const double row[] = {time,",
    )
    s = change(
        s,
        "iw,w.x-iw,w.x,w.b,w.k};",
        """iw,w.x-iw,w.x,w.b,w.k,
             y[H],y[MASS],w.acc,w.e,w.p,z.minr,z.minn,z.minf,z.maxrx,z.minmass,z.mass,
             m[14],m[15],m[24],m[40],m[41],z.f_node_r,z.f_node_u,z.f_node_rx,
             w.dk,w.dv,w.gamma,m[12],m[38],y[CHI],y[CHI_VEL],y[LOCAL_POSITION]};""",
    )
    s = change(
        s,
        "    int steps = 0;",
        """    ShellState previous_mark{};
    Diag previous_geom{};
    bool have_geom=false;
    int steps = 0;""",
    )
    s = change(
        s,
        "        bool check = steps % 32 == 0 || t < .025;",
        """        // The location of a marginal sphere can differ from either annulus endpoint.
        // Examine every accepted radial state throughout the continuation interval.
        bool check = steps % 32 == 0 || t < .025 || y[A_W]<1.6001;""",
    )
    s = change(
        s,
        "y[SU] - last_source_trace >= (y[SU] <= .2 ? .0001 : .0005)",
        """y[SU] - last_source_trace >= (y[A_W] < 1.6001 ? .0001 : (y[SU] <= .2 ? .0001 : .0005))
            || (y[A_W]<1.6001 && (std::abs(y[PI])<.004 || std::abs(y[PHI]-support_begin)<.0005))""",
    )
    s = change(
        s,
        "            if (!std::isfinite(z.mass) || z.minn <= 0)",
        """            if(envelope_active) {
                peak("envelope_H_over_m", y[H]/chi.mass);
                peak("envelope_mdot_over_m2", chi.mass_slope*y[PI]/(chi.mass*chi.mass));
                peak("envelope_width_over_m", chi.width/chi.mass);
            }
            if (y[A_W]<1.6001) {
                const int guard = z.minn<=0. || z.minr<=0. || !std::isfinite(z.mass) ? 2 :
                      z.minf<=0. ? 1 : z.maxrx>=0. || z.minmass<=0. ? 3 :
                      out["friedmann_error"]>=1.e-7 || out["source_balance_error"]>=1.e-7 ? 4 :
                      envelope_active && (std::abs(y[H]/chi.mass)>=.01 ||
                        std::abs(chi.mass_slope*y[PI]/(chi.mass*chi.mass))>=.01 || chi.width/chi.mass>=.01) ? 5 : 0;
                if(guard) {
                    if(!have_geom) throw std::runtime_error("Missing pre-guard radial state");
                    const auto now=shell_state(t,y,wall(y,y[s.index(0,I)]));
                    save_bracket(out,"guard",previous_mark,now);
                    save_geo(out,"guard_left",previous_geom); save_geo(out,"guard_right",z);
                    out["continuation_guard"]=guard; break;
                }
                previous_geom=z; have_geom=true;
            }
            if (!std::isfinite(z.mass) || z.minn <= 0)""",
    )
    s = change(
        s,
        "        const Mark left=mark(t,previous_wall);",
        "        const Mark left=mark(t,previous_wall);\n        previous_mark=shell_state(t,y,previous_wall);",
    )
    s = change(
        s,
        "        const double a = y[A_W], h = y[H];",
        """        const double a = y[A_W], h = y[H];
        const auto next=shell_state(t+dt,y,wnew);
        for (int i=16; i>=10; --i) {
            const double level=i/10.;
            if (olda>=level && a<level) save_bracket(out,"radius"+std::to_string(i),previous_mark,next);
        }
        if(oldphi<support_begin && y[PHI]>=support_begin) save_bracket(out,"drive_up",previous_mark,next);
        if(oldphi<support_begin+support_width && y[PHI]>=support_begin+support_width)
            save_bracket(out,"drive_exit_up",previous_mark,next);
        if(oldphi<prepare_phi && y[PHI]>=prepare_phi) save_bracket(out,"prepare_up",previous_mark,next);
        if(oldphi>=prepare_phi && y[PHI]<prepare_phi) save_bracket(out,"prepare_down",previous_mark,next);
        if(oldpi>0 && y[PI]<=0 && oldphi>support_begin) save_bracket(out,"turn",previous_mark,next);
        if(oldh<0 && h>=0) save_bracket(out,"bounce",previous_mark,next);
        if(envelope_active && oldphi>=support_begin+support_width && y[PHI]<support_begin+support_width)
            save_bracket(out,"drive_return",previous_mark,next);
        if(left[9]==0. && y[DAUGHTER_REST]>0.) save_bracket(out,"birth",previous_mark,next);""",
    )
    s = change(
        s,
        "                y[CHI]=0.; y[CHI_VEL]=0.;",
        '                save_shell(out,"handover_resolved",next);\n                y[CHI]=0.; y[CHI_VEL]=0.;',
    )
    s = change(
        s,
        "        if(found_birth && crossed_common) break;",
        "        if(found_birth) break;",
    )
    s = change(s, "a < 1.6 || a > radius_limit", "a < 1.0 || a > radius_limit")
    s = change(s, "y[A_W]<1.6;", "y[A_W]<1.0;")
    s = change(
        s,
        '    out["end_tau"] = t;',
        """    save_geo(out,"end_geom",z);
    save_shell(out,"final",shell_state(t,y,wall(y,y[s.index(0,I)])));
    out["end_tau"] = t;""",
    )
    cpp.write_text(s)
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-I",
            str(research / POLAR / "parent/parent/parent/prior/boost"),
            "-I",
            str(base),
            "-I",
            str(HERE),
            str(cpp),
            "-o",
            str(work / "scan"),
        ],
        check=True,
    )
    return old, driver, cfg, original, runner


def block(raw, prefix):
    return {k[len(prefix) :]: v for k, v in raw.items() if k.startswith(prefix)}


def parameters(cfg):
    keys = (
        "drive_amplitude",
        "drive_width",
        "drive_start",
        "daughter_mass",
        "initial_mass_ratio",
        "final_mass_ratio",
        "decay_threshold",
        "decay_width",
        "preparation_field",
        "preparation_width",
        "preparation_gauge_increment",
        "preparation_energy",
        "exit_field",
        "exit_width",
        "depth",
    )
    return dict(
        {k: cfg[k] for k in keys},
        initial_neutral_mass=2 * cfg["daughter_mass"] * cfg["initial_mass_ratio"],
        return_field=cfg["drive_start"] + cfg["drive_width"],
        old_radius_limit=1.6,
        continuation_radius_limit=1.0,
        first_marginal_norm=0.0,
        local_adiabatic_limit=0.01,
    )


def finish(row, history, prior, barrier):
    label = row["label"]
    old = row["events"]["radius16"]["right"]
    archived = prior[label]
    np.testing.assert_allclose(
        old["action"], archived["milestones"]["end_osc_action"], atol=0.0, rtol=2e-9
    )
    if old["D"] != archived["diagnostics"]["end_rest"]:
        raise ValueError("Archived daughter-rest state changed")
    if row["mode"] == "two_mode":
        earlier = barrier["rows"][label]
        times = [earlier["t_entry"], earlier["t_end"]]
        phi = np.interp(times, history["t"], history["phi"])
        pi = np.interp(times, history["t"], history["pi"])
        np.testing.assert_allclose(
            phi, [barrier["phi_start"], barrier["phi_top"]], rtol=2e-11, atol=1e-15
        )
        np.testing.assert_allclose(
            pi,
            [earlier["entry_speed"], np.sqrt(2 * earlier["end_kinetic"])],
            rtol=2e-11,
            atol=1e-15,
        )
        row["archived_time_checks"] = [
            dict(t=float(t), phi=float(f), pi=float(v))
            for t, f, v in zip(times, phi, pi)
        ]
        peak = row["events"]["turn"]
        a, b = peak["left"], peak["right"]
        step = b["t"] - a["t"]
        frac = a["pi"] / (a["pi"] - b["pi"])
        dt = frac * step
        phi = a["phi"] + 0.5 * a["pi"] * dt
        row["turn_estimate"] = dict(
            t=a["t"] + dt,
            phi=phi,
            bracket_step=step,
            difference_from_highest_accepted=phi - row["diagnostics"]["peak_phi"],
            right_phi_trapezoid_residual=b["phi"]
            - a["phi"]
            - 0.5 * step * (a["pi"] + b["pi"]),
        )
    return row


def run(context, label, work, traces, prior, barrier):
    old, driver, cfg, original, runner = context
    mesh, mode, scale = old["selection"]()[label]
    if mode == "two_mode":
        omega = old["TWO_MODE_SCALE"]
        g = old["TWO_MODE_G1"] * math.sqrt(omega)
        omega2 = 4 * omega
        g2 = 3 * math.sqrt(omega)
    else:
        omega = scale / cfg["depth"]
        g = 2 * math.sqrt(omega)
        omega2 = g2 = 0.0
    binary = work / (label + ".bin")
    command = work / (label + ".sh")
    args = [
        3 if mode == "two_mode" else 0,
        omega,
        0.0,
        binary,
        g,
        omega2,
        g2,
        old["ISOLATED_FLUENCE"],
    ]
    command.write_text(
        original.read_text().rstrip() + " " + shlex.join(list(map(str, args))) + "\n"
    )
    command.chmod(0o700)
    factor, cells = driver["METHODS"][mesh]
    settings = dict(
        cfg,
        dose=cfg["dose"],
        end=30.0,
        sample=0,
        cfl=cfg["cfl"] * factor,
        early_cells=cfg["early_cells"] * cells,
        late_cells=cfg["late_cells"] * cells,
        final_gauge_increment=2.5,
    )
    raw = runner(command, settings)
    columns = old["COLUMNS"] + EXTRA
    arr = np.fromfile(binary, dtype=np.float64).reshape(-1, len(columns))
    history = dict(zip(columns, arr.T))
    if not np.isfinite(arr).all() or not np.all(np.diff(history["sigma"]) > 0):
        raise ValueError(f"Corrupt trace {label}")
    events = {}
    for key in raw:
        if key.startswith("evt_") and key.endswith("_left_t"):
            name = key[4:-7]
            events[name] = {
                side: block(raw, "evt_" + name + "_" + side + "_")
                for side in ("left", "right")
            }
    guards = {
        1: "first_marginal_sphere",
        2: "gaussian_chart_limit",
        3: "positive_mass_or_orientation_limit",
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
        raise ValueError("Unidentified stop")
    d = {
        k: raw[k]
        for k in (
            "end_tau",
            "end_radius",
            "end_phi",
            "end_pi",
            "peak_phi",
            "peak_K",
            "min_wall_radius",
            "max_wall_radius",
            "min_lapse",
            "min_radial_gradient_norm",
            "min_areal_radius",
            "max_inward_radius_derivative",
            "min_bulk_mass",
            "friedmann_error",
            "tube_mass_error",
            "tube_radius_error",
            "sheet_balance_error",
            "driver_balance_error",
            "source_balance_error",
            "source_moment_error",
            "end_source_energy",
            "end_transmitted",
            "end_expansion",
            "end_moment",
            "surface_balance_error",
            "oscillator_balance_error",
            "gas_balance_error",
            "birth_rest_error",
            "pair_number_error",
            "fluid_balance_error",
            "tube_incident_proper_energy",
            "tube_returned_proper_energy",
            "wall_incident_proper_energy",
            "wall_outgoing_proper_energy",
            "steps",
        )
    }
    d.update(
        {
            k: raw.get(k)
            for k in (
                "drive_begin_time",
                "drive_end_time",
                "handover_time",
                "handover_action",
                "before_mass_time",
                "opening_time",
                "envelope_H_over_m",
                "envelope_mdot_over_m2",
                "envelope_width_over_m",
            )
        }
    )
    row = dict(
        label=label,
        mesh=mesh,
        mode=mode,
        status=status,
        omega=omega,
        omega2=omega2,
        g=g,
        g2=g2,
        U0=raw["source_U0"],
        events=events,
        diagnostics=d,
        final=block(raw, "final_"),
        end_geometry=block(raw, "end_geom_"),
        handover_resolved=block(raw, "handover_resolved_"),
        guard_left=block(raw, "guard_left_"),
        guard_right=block(raw, "guard_right_"),
    )
    old_right = events["radius16"]["right"]
    ref = prior[label]
    df = ref["diagnostics"]
    matches = {
        "t": ref["end_time"],
        "a": ref["end_radius"],
        "phi": ref["end_phi"],
        "pi": df["end_pi"],
        "H": ref["end_H"],
        "action": ref["milestones"]["end_osc_action"],
        "D": df["end_rest"],
        "C": df["tube_incident_proper_energy"],
        "R": df["tube_returned_proper_energy"],
        "far": df["end_transmitted"],
        "expansion": df["end_expansion"],
        "q1": df["end_source_q"],
        "p1": df["end_source_p"],
        "q2": df["end_source_q2"],
        "p2": df["end_source_p2"],
    }
    np.testing.assert_allclose(
        [old_right[k] for k in matches], list(matches.values()), rtol=1e-11, atol=1e-15
    )
    row["old_cutoff_max_abs_difference"] = max(
        abs(old_right[k] - v) for k, v in matches.items()
    )
    if status == "neutral_drive_return":
        left = events["drive_return"]["left"]
        right = events["drive_return"]["right"]
        thr = cfg["drive_start"] + cfg["drive_width"]
        delta = (thr - left["phi"]) / left["pi"]
        dt = right["t"] - left["t"]
        if not (
            0 <= delta <= dt * 1.00001 and left["pi"] < 0 and left["active"] == 1.0
        ):
            raise ValueError("Invalid pre-entry extrapolation")
        row["return_from_valid_side"] = dict(
            t=left["t"] + delta,
            a=left["a"] * (1 + left["H"] * delta),
            H=left["H"] + (left["acc"] - left["H"] ** 2) * delta,
            phi=thr,
            pi=left["pi"] + left["ddphi"] * delta,
            mu=left["mu"] + left["mu_dot"] * delta,
            action=left["action"],
            mass=left["mass"],
            step=dt,
            prestep_extrapolation=delta,
        )
    if d["friedmann_error"] >= 1e-7 or d["source_balance_error"] >= 1e-7:
        raise ValueError("Parent numerical checks failed")
    finish(row, history, prior, barrier)
    if traces is not None:
        with tempfile.TemporaryDirectory(dir=traces) as tmp:
            file = Path(tmp) / (label + ".npz")
            np.savez_compressed(
                file,
                **history,
                omega=omega,
                omega2=omega2,
                g=g,
                g2=g2,
                U0=raw["source_U0"],
            )
            file.replace(traces / file.name)
    print(label, status, d["end_tau"], d["end_radius"], d["peak_phi"], flush=True)
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, default=HERE.parent.parent)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--traces", type=Path)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--only", choices=CASES, nargs="+")
    a = p.parse_args()
    if a.jobs < 1:
        p.error("Positive job count required")
    labels = a.only or CASES
    if len(set(labels)) != len(labels):
        p.error("Repeated run label")
    if a.traces:
        a.traces.mkdir(parents=True, exist_ok=True)
    r = a.research.resolve()
    prior = {
        x["label"]: x
        for x in json.loads((r / PREVIOUS / "live/results.json").read_text())["rows"]
    }
    barrier = json.loads((r / PREVIOUS / "barrier/results.json").read_bytes())
    with tempfile.TemporaryDirectory(prefix="hdblast-contracting-") as temp:
        work = Path(temp)
        ctx = build(r, work)
        with ThreadPoolExecutor(a.jobs) as pool:
            rows = list(
                pool.map(
                    lambda label: run(ctx, label, work, a.traces, prior, barrier),
                    labels,
                )
            )
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.output.parent) as tmp:
        f = Path(tmp) / "results.json"
        f.write_text(
            json.dumps(
                {"parameters": parameters(ctx[2]), "rows": rows},
                indent=2,
                sort_keys=True,
                allow_nan=False,
            )
            + "\n"
        )
        f.replace(a.output)


if __name__ == "__main__":
    main()
