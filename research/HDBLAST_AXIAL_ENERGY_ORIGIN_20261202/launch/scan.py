"""Vary the outer launch amplitude in the fully coupled, one-mode parent."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import shlex
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
KEYS = ("t", "a", "H", "phi", "K", "field", "net", "pump", "work", "D", "emitted", "mass_ratio", "electric", "magnetic")
COMMON = 6.251625052306012
METHODS = {"nominal": (0.5, 1), "half_step": (0.25, 1), "double_mesh": (0.5, 2), "quad_mesh": (0.5, 4)}


def build(prior, work):
    envelope = runpy.run_path(str(prior / "prior/envelope/build.py"))
    feedback = runpy.run_path(str(prior / "feedback/feedback.py"))
    boost = runpy.run_path(str(prior / "boost/evolve.py"))
    source = envelope["transform"]((prior / "prior/coupled/joined_forward.cpp").read_text(), centered=True)
    source = boost["make_source"](source, feedback, (prior / "feedback/angular.hpp").read_text())
    # Do not add any evolved state. Record accepted left and right endpoints of
    # the first step with positive daughter rest and of the common-time step.
    change = feedback["change"]
    source = change(source, "    int steps = 0;", """
    const double common_time = COMMON_TIME;
    const char *names[] = {"t","a","H","phi","K","field","net","pump","work","D","emitted","mass_ratio","electric","magnetic"};
    using Mark = std::array<double,14>;
    auto mark = [&](double time, const Values &w) -> Mark {
        return {time,y[A_W],y[H],y[PHI],w.k,std::pow(y[A_W],4)*w.sheet,
                y[WAVE_TO_SHEET],y[SCALAR_TO_SHEET],y[ELECTRIC_WORK_A4],
                y[DAUGHTER_REST],y[EMITTED],oscillator(y).mass_ratio,w.x,w.b};
    };
    auto store = [&](const std::string& tag,const Mark& row){
        for(size_t i=0;i<row.size();i++) out[tag+"_"+names[i]]=row[i];
    };
    out["peak_phi"]=0.; out["peak_K"]=0.; out["min_wall_radius"]=y[A_W]; out["max_wall_radius"]=y[A_W];
    bool found_birth=false, crossed_common=false;
    int steps = 0;""".replace("COMMON_TIME", repr(COMMON)))
    source = change(source, "const auto previous_wall=wall(y,y[s.index(0,I)]);",
                    "const auto previous_wall=wall(y,y[s.index(0,I)]);\n        const Mark left=mark(t,previous_wall);")
    source = change(source, "Values wnew = wall(y, y[s.index(0, I)]);", """Values wnew = wall(y, y[s.index(0, I)]);
        out["peak_phi"]=std::max(out["peak_phi"],y[PHI]);
        out["peak_K"]=std::max(out["peak_K"],wnew.k);
        out["min_wall_radius"]=std::min(out["min_wall_radius"],y[A_W]);
        out["max_wall_radius"]=std::max(out["max_wall_radius"],y[A_W]);
        if(!found_birth && y[DAUGHTER_REST]>0.) {
            store("birth_left",left); store("birth_right",mark(t+dt,wnew)); found_birth=true;
        }
        if(!crossed_common && t<=common_time && common_time<=t+dt){
            store("common_left",left); store("common_right",mark(t+dt,wnew)); crossed_common=true;
        }""")
    source = change(source, "        t += dt;", "        t += dt;\n        if(found_birth && crossed_common) break;")
    guard = 'throw std::runtime_error("Drive re-entry outside averaged model");'
    source = change(source, guard, '''{
            std::cerr << "reentry_state " << std::setprecision(17) << t+dt << " " << a
                      << " " << y[PHI] << " " << out["peak_phi"] << " "
                      << found_birth << " " << crossed_common << std::endl;
            throw std::runtime_error("Drive re-entry outside averaged model");
        }''')
    src = work / "scan.cpp"
    src.write_text(source)
    exe = work / "scan"
    subprocess.run(["g++", "-std=c++17", "-O3", "-I", str(prior / "boost"), str(src), "-o", str(exe)], check=True)
    return exe


def assemble(polarization, work):
    parent = polarization / "parent"
    history = parent / "parent/history"
    prior = parent / "parent/parent/prior"
    meta = json.loads((history / "markers.json").read_bytes())
    if meta["runs"]["dedicated_half"]["channel_fraction"] != 1.0:
        raise ValueError("Dedicated collision fraction changed")
    with np.load(history / "dedicated_half.npz") as sample:
        if sample["t"][0] != COMMON:
            raise ValueError("Archived left birth bracket changed")
    cfg = json.loads((prior / "prior/envelope/ENVELOPE.json").read_bytes())["parameters"]["mass_4e12"]
    command = work / "invoke"
    args = ["2", str(meta["action"]), str(prior / "boost/BOOST_TABLE.dat"), "1"]
    command.write_text('#!/bin/sh\nexec '+shlex.quote(str(build(prior, work)))+' "$@" '+shlex.join(args)+'\n')
    command.chmod(0o755)
    return cfg, command, runpy.run_path(str(prior / "prior/coupled/joined.py"))["run"]


def solve(context, amplitude, mesh, gauge_increment=2.5):
    cfg, command, run = context
    factor, cells = METHODS[mesh]
    settings = dict(cfg, dose=cfg["dose"]*amplitude**2, end=30., sample=0,
                    cfl=cfg["cfl"]*factor, early_cells=cfg["early_cells"]*cells,
                    late_cells=cfg["late_cells"]*cells, final_gauge_increment=gauge_increment)
    try:
        result = run(command, settings)
    except subprocess.CalledProcessError as exc:
        if "Drive re-entry outside averaged model" in (exc.stderr or ""):
            lines = [v.split()[1:] for v in exc.stderr.splitlines() if v.startswith("reentry_state ")]
            if len(lines) != 1 or len(lines[0]) != 6:
                raise ValueError("Missing drive re-entry state") from exc
            time, radius, phi, maximum, birth, common = map(float, lines[0])
            return dict(amplitude=amplitude, mesh=mesh, final_gauge_increment=gauge_increment,
                        status="averaged_drive_reentry_failure", end_time=time, end_radius=radius,
                        end_phi=phi, peak_phi=maximum, saw_birth=bool(birth), crossed_common=bool(common))
        if "Gaussian chart failed" in (exc.stderr or ""):
            return dict(amplitude=amplitude, mesh=mesh, final_gauge_increment=gauge_increment,
                        status="gaussian_chart_failure")
        raise RuntimeError(exc.stderr) from exc
    def with_units(state):
        # The round unit three-sphere volume is factored out of proper energy.
        a = state["a"]
        state["proper_volume_energy"] = state["field"] / a
        state["local_energy_density"] = state["field"] / a**4
        return state

    def record(label):
        state = with_units({k: result[label+"_"+k] for k in KEYS})
        local = 0.5 * state["K"] * (state["electric"]**2 + state["magnetic"]**2)
        np.testing.assert_allclose(local, state["local_energy_density"], rtol=4e-14, atol=1e-24)
        return state
    birth = None
    if "birth_left_t" in result:
        left, right = record("birth_left"), record("birth_right")
        if not (left["D"] == 0 < right["D"] and left["t"] < right["t"]):
            raise ValueError("Invalid first birth bracket")
        birth = dict(left=left, right=right)
    common = None
    if "common_left_t" in result:
        left, right = record("common_left"), record("common_right")
        f = (COMMON-left["t"])/(right["t"]-left["t"])
        if not 0 <= f <= 1:
            raise ValueError("Common time outside step")
        common = with_units({k:(1-f)*left[k]+f*right[k] for k in KEYS})
    if birth and common:
        status = "both_markers"
    elif result["stop_turnaround"]:
        status = "parent_turnaround_stop"
    elif result["stop_contraction_limit"]:
        status = "parent_contraction_stop"
    elif result["stop_radius_limit"]:
        status = "parent_radius_stop"
    elif np.isclose(result["end_tau"], settings["end"], rtol=0, atol=1e-9):
        status = "horizon"
    else:
        raise ValueError("Unexplained termination")
    checks = {k: result[k] for k in ("friedmann_error","sheet_balance_error","driver_balance_error",
                                        "min_lapse","min_areal_radius","min_radial_gradient_norm")}
    for mark in ([birth["left"],birth["right"]] if birth else []) + ([common] if common else []):
        if abs(mark["field"]-mark["net"]-mark["pump"]+mark["work"]) > 1e-4 * max(1,mark["field"]):
            raise ValueError("Axial field energy ledger did not close")
    return dict(amplitude=amplitude, mesh=mesh, final_gauge_increment=gauge_increment,
                status=status, end_time=result["end_tau"], end_radius=result["end_radius"],
                end_phi=result["end_phi"], end_H=result["end_H"], birth=birth, common=common, diagnostics=checks,
                milestones={k:result.get(k) for k in ("peak_phi","peak_K","min_wall_radius",
                  "max_wall_radius","plateau_tau","prepare_time","exit_tau","exit_complete_tau",
                  "bounce_tau","maximum_tau","end_osc_action")})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--polarization",type=Path,default=HERE.parent.parent/"HDBLAST_POLARIZATION_20261121")
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=2)

    args=p.parse_args()
    if args.jobs < 1:
        p.error("jobs must be positive")
    # Exploratory amplitudes, followed by time and radial refinement of selected histories.
    samples = {"nominal": (0.0, .9, .95, .975, .99, .995, .998, .999, .9995,
                           .9999, .99999, 1., 1.00001, 1.0001, 1.0005, 1.001,
                           1.002, 1.005, 1.01, 1.025, 1.05, 1.1),
               "half_step": (.9995, .9999, 1., 1.0005, 1.001),
               "double_mesh": (.9, .9995, .9999, .99999, 1., 1.00001, 1.0005, 1.001, 1.05, 1.1),
               "quad_mesh": (1., 1.001)}
    tasks = [(amp, mesh, 2.5) for mesh, amps in samples.items() for amp in amps]
    # Keep the shell's electromagnetic coefficient high through the normal release,
    # letting the scalar, radius and propagating fields respond to this change.
    tasks.extend((1., mesh, 3400.) for mesh in ("nominal", "half_step", "double_mesh"))
    with tempfile.TemporaryDirectory() as tmp:
        ctx=assemble(args.polarization.resolve(),Path(tmp))
        def one(task):
            row=solve(ctx,*task)
            b=row.get("birth")
            print(row["amplitude"],row["mesh"],row["status"],row.get("end_time"),
                  (b["left"]["t"],b["left"]["field"]) if b else None,flush=True)
            return row
        with ThreadPoolExecutor(args.jobs) as pool:
            rows=list(pool.map(one,tasks))
    reference=next(row for row in rows if row["mesh"]=="nominal" and row["amplitude"]==1 and row["final_gauge_increment"]==2.5)
    with np.load(args.polarization/"parent/parent/history/dedicated_half.npz") as h:
        b=reference["birth"]["left"]
        # The archived charged-particle history stores X and B. The parent
        # benchmark has final K = 0.001 * 40 + 2.5 after the release completes.
        expected_K = 2.54
        stored=.5*expected_K*h["a"][0]**4*(h["X"][0]**2 + h["B"][0]**2)
        np.testing.assert_allclose([b["t"], b["a"], b["field"], b["K"]],
                                   [h["t"][0], h["a"][0], stored, expected_K], rtol=2e-8, atol=3e-10)
    for row in rows:
        if row["status"] in ("gaussian_chart_failure","averaged_drive_reentry_failure"):
            continue
        d=row["diagnostics"]
        if not (d["friedmann_error"] < 1e-7 and d["min_lapse"] > 0 and d["min_areal_radius"] > 0):
            raise ValueError(("Geometry check failed",row["amplitude"],row["mesh"],d))
    args.output.write_text(json.dumps(rows,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
