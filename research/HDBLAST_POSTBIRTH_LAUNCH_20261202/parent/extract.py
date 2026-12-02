"""Rerun the coupled wall backgrounds and extract the prescribed particle inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import runpy
import shlex
import tempfile

import numpy as np
from scipy.integrate import cumulative_trapezoid

AXIAL = "HDBLAST_AXIAL_CURRENT_20261121"
POLARIZATION = "HDBLAST_POLARIZATION_20261121"
ORIGIN = "HDBLAST_AXIAL_ENERGY_ORIGIN_20261202"
MESHES = {1: ("native", "nominal"), 2: ("double", "double_mesh"), 4: ("quad", "quad_mesh")}
BUFFER = 0.0005


def label(amplitude, mesh):
    return f"a{round(1000*amplitude)}_" + MESHES[mesh][0]


def reference_rows(root):
    rows = json.loads((root / ORIGIN / "launch/results.json").read_bytes())
    return {label(r["amplitude"], mesh): r["birth"]
            for r in rows for mesh, (_, tag) in MESHES.items()
            if r["amplitude"] in (1., 1.001) and r["mesh"] == tag and r["final_gauge_increment"] == 2.5}


def solve(amplitude, mesh, prior, exe, meta, tmp, end):
    name = label(amplitude, mesh)
    trace = tmp / (name + ".bin")
    command = tmp / name
    fraction = meta["runs"]["dedicated_half"]["channel_fraction"]
    tail = [2, meta["action"], prior / "boost/BOOST_TABLE.dat", 1, fraction, trace]
    command.write_text("#!/bin/sh\nexec " + shlex.quote(str(exe)) + ' "$@" ' + shlex.join(list(map(str, tail))) + "\n")
    command.chmod(0o755)
    cfg = json.loads((prior / "prior/envelope/ENVELOPE.json").read_bytes())["parameters"]["mass_4e12"]
    settings = dict(cfg, dose=cfg["dose"]*amplitude**2, end=end, sample=0, cfl=.5*cfg["cfl"],
                    early_cells=mesh*cfg["early_cells"], late_cells=mesh*cfg["late_cells"])
    diag = runpy.run_path(str(prior / "prior/coupled/joined.py"))["run"](command, settings)
    if abs(diag["end_tau"]-end) > 2.e-12 or any(v for k, v in diag.items() if k.startswith("stop_")):
        raise ValueError((name, "premature termination", diag["end_tau"], end))
    return trace, diag


def postbirth(amplitude, mesh, root, axial, meta, birth, age, trace, diag, out):
    name = label(amplitude, mesh)
    spec = meta["runs"]["dedicated_half"]
    model = root / POLARIZATION
    channels = json.loads((model / "fields/FIELDS.json").read_bytes())["dedicated_half"]["channels"]
    columns = axial["BASE"] + axial["EXTRA"]
    waves = axial["WAVES"]
    raw = np.memmap(trace, mode="r", dtype="=f8").reshape(-1, len(columns) + 3*len(waves))
    first_positive = np.flatnonzero(raw[:,columns.index("D")]>0.)
    if not len(first_positive) or first_positive[0] == 0 or not np.isfinite(raw).all():
        raise ValueError((name, "missing first accepted birth or nonfinite trace"))
    first = first_positive[0]-1
    rows = raw[first:]
    h = {k: rows[:,i] for i,k in enumerate(columns)}
    t, a, D, k = (h[key] for key in ("t", "a", "D", "K"))
    for i, bracket in enumerate(("left", "right")):
        for rec_key, ref_key in [("t","t"),("a","a"),("K","K"),("D","D"),("X","electric"),("B","magnetic"),("R","mass_ratio")]:
            ref = birth[bracket][ref_key]
            if not np.isclose(h[rec_key][i], ref, atol=2.e-14, rtol=2.e-11):
                raise ValueError((name, "birth bracket", bracket, rec_key, h[rec_key][i], ref))
    if D[0] != 0 or np.any(np.diff(t)<=0) or np.any(np.diff(D)<0) or np.any(k!=2.54):
        raise ValueError((name, "invalid postbirth plateau or clock"))
    if abs(t[-1]-t[0]-age-BUFFER)>2.e-12:
        raise ValueError((name,"incomplete age interval"))
    q = meta["charge_to_mass"]
    h["J"] = a**3*h["current"]
    fluid = q*D*h["u"]/np.hypot(1.,h["u"])
    current_error = float(max(abs(h["J"]-fluid))/max(abs(h["J"])))
    if current_error > 2.e-12:
        raise ValueError((name,"fluid current differs",current_error))
    h["I"] = q*cumulative_trapezoid(a*h["X"], t, initial=0.)
    h["work_fraction"] = cumulative_trapezoid(abs(h["J"]*h["X"]),t,initial=0.)/spec["absolute_work"]
    modes = rows[:,len(columns):].reshape(-1,3,len(waves))
    if np.any(np.asarray(raw[:,-len(waves):])!=0):
        raise ValueError((name, "unforced field changed"))
    # The 'early' probe calls the original dose-dependent incoming waveform.
    # The compact late profile is a unit input independent of the axial dose.
    factors = [channels["2_early"]["flux_normalizing_multiplier"], amplitude*channels["2_late_birth"]["flux_normalizing_multiplier"]]
    emitted = np.array(factors)**2 * modes[-1,:2,waves.index("emitted")]
    for i, scale in enumerate(factors):
        for var in ("E","B","I"):
            h[var+str(i+1)] = scale*modes[:,i,waves.index(var)]
    for key in ("action","charge_to_mass","daughter_mass_L"):
        h[key] = meta[key]
    h["channel_fraction"] = spec["channel_fraction"]
    # Replay upstream fields independently at every saved knot.
    full_replay = {"axial": axial["reconstruct"](t, a, k, h["X"], h["B"], h["incoming"], h["J"])}
    zeros = np.zeros_like(t)
    for i in ("1","2"):
        full_replay["transverse_"+i] = axial["reconstruct"](t, a, k, h["E"+i], h["B"+i], h["I"+i], zeros)
    for key, check in full_replay.items():
        if max(check[x] for x in ("max_F_error_over_peak", "max_G_error_over_peak","ledger_residual_over_peak"))>1.e-5:
            raise ValueError((name,key,"Maxwell replay",check))
    archived = {}
    if (amplitude,mesh) == (1.,1):
        with np.load(model / "parent/parent/history/dedicated_half.npz") as old:
            for key in old.files:
                baseline = old[key]
                diff = float(max(abs(np.interp(old["t"],t,h[key])-baseline)))
                if diff>1.e-8+2.e-6*max(abs(baseline)):
                    raise ValueError((name,"nominal archive",key,diff))
                archived[key] = diff
        for axis, channel in [("1","2_early"),("2","2_late_birth")]:
            for marker, entry in spec["markers"].items():
                for key in ("E","B"):
                    val = float(np.interp(entry["time"], t, h[key+axis]))
                    ref = channels[channel]["markers"][marker][key]
                    if not np.isclose(val,ref,rtol=2.e-6,atol=1.e-8):
                        raise ValueError((name,"nominal transverse archive",axis,marker,key,val,ref))
    stop = t[0]+age
    proper_times = np.r_[t[t<stop], stop]
    impulse_density = np.interp(proper_times,t,a*h["X"])
    signed = float(np.trapezoid(impulse_density,proper_times))
    flips = np.flatnonzero(np.signbit(impulse_density[:-1]) != np.signbit(impulse_density[1:]))
    # Insert each interpolated zero for the exact absolute integral of the linear interpolant.
    times_zero = proper_times[flips] - impulse_density[flips]*np.diff(proper_times)[flips]/np.diff(impulse_density)[flips]
    gross_times = np.sort(np.r_[proper_times,times_zero])
    absolute = float(np.trapezoid(abs(np.interp(gross_times,proper_times,impulse_density)),gross_times))
    impulse = dict(signed_integral_aX=signed, absolute_integral_aX=absolute,
                   absolute_signed_over_absolute=abs(signed)/absolute,
                   sign_reversal_ages=(times_zero-t[0]).tolist())
    out.mkdir(parents=True,exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=out, suffix=".npz", delete=False) as staging:
        staged = Path(staging.name)
    try:
        np.savez_compressed(staged, **h)
        staged.replace(out/(name+".npz"))
    finally:
        staged.unlink(missing_ok=True)
    end_keys = ("a","H","K","D","R","X","B","incoming","E1","B1","I1","E2","B2","I2","J","tube_time")
    return dict(amplitude=amplitude, mesh_multiplier=mesh, rows=len(t), birth_left=float(t[0]),
                birth_right=float(t[1]), matched_end=float(stop), buffered_end=float(t[-1]),
                birth_state={v:float(h[v][0]) for v in end_keys},
                matched_end_state={v:float(np.interp(stop,t,h[v])) for v in end_keys},
                gauge_min=float(min(k)),gauge_max=float(max(k)),axial_parent_impulse=impulse,
                nonincreasing_birth_steps=int(np.count_nonzero(np.diff(D)<=0)),
                min_birth_step=float(min(np.diff(D))),current_normalization_error=current_error,
                source_multipliers=factors,unit_mode_emitted=emitted.tolist(),axial_emitted=float(h["emitted"][-1]),
                archived_control_max_absolute_error=archived,field_replay_through_buffer=full_replay,
                native_diagnostics={k:v for k,v in diag.items() if k.startswith("stop_") or
                                    k in ("friedmann_error","min_lapse","min_areal_radius","min_radial_gradient_norm",
                                          "sheet_balance_error","driver_balance_error","fluid_balance_error")})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--research", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--jobs", type=int, default=2)
    p.add_argument("--meshes", type=int, nargs="+", choices=list(MESHES), default=[1,2,4],
                   help="Multipliers of the native radial cell counts")
    args = p.parse_args()
    root = args.research.resolve()
    out = args.output_dir.resolve()
    birth = reference_rows(root)
    age = 7.05-birth["a1000_native"]["left"]["t"]
    axial = runpy.run_path(str(root/AXIAL/"fields/extract.py"))
    pol = root/POLARIZATION
    meta = json.loads((pol/"parent/parent/history/markers.json").read_bytes())
    with tempfile.TemporaryDirectory(prefix="hdblast-changed-wall-") as folder:
        tmp = Path(folder)
        prior, exe = axial["build"](pol,tmp)
        def one(case):
            amp, mesh = case
            name = label(amp,mesh)
            trace, diag = solve(amp,mesh,prior,exe,meta,tmp,birth[name]["left"]["t"]+age+BUFFER)
            return name,postbirth(amp,mesh,root,axial,meta,birth[name],age,trace,diag,out)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            results = dict(pool.map(one, [(a,m) for m in args.meshes for a in (1.,1.001)]))
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(dict(matched_age=age,runs=results),indent=2,sort_keys=True,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
