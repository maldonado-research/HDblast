"""Recover every time step up to the last zero-daughter state of the published radial run."""
import argparse
import json
from pathlib import Path
import runpy
import shlex
import subprocess
import tempfile

import numpy as np

RESEARCH = Path(__file__).resolve().parents[2]
POL = RESEARCH / "HDBLAST_POLARIZATION_20261121"
AXIAL = RESEARCH / "HDBLAST_AXIAL_CURRENT_20261121"
FIELDS = ("t a K X B I D phi pi H dotK dotK_release net pump pump_release work "
          "scalar_em3 scalar_pressure3 parent_drive3 parent_mass3 scalar_energy3 "
          "emitted3 returned3 shell_in3 shell_out3 total_shell3 shell_pressure3 parent_pressure3 parent_density rad_density gas_density").split()


def replace_once(code, old, new):
    if code.count(old) != 1:
        raise ValueError("Unexpected upstream C++ source near " + old[:60])
    return code.replace(old, new)


def build(folder):
    # Use the exact radial dynamics and probe channels of the kinetic benchmark.
    extraction = runpy.run_path(str(AXIAL / "fields/extract.py"))
    parent, _ = runpy.run_path(str(POL / "fields/launch.py"))["build"](
        POL / "parent", folder, extraction["CHANNELS"])
    source = folder / "probe.cpp"
    code = source.read_text()
    start = code.index("        if(t<.020 || t>6.18 || t-last_probe_print>=.0004)")
    end = code.index("        const double margin=gas.intrinsic_random", start)
    code = code[:start] + "        observe(t+dt);\n" + code[end:]
    anchor = "    while (t + 1e-13 < end) {"
    observer = """
    auto observe = [&](double time) {
        const double a=y[A_W], i=y[s.index(0,I)], a3=a*a*a;
        const auto w=wall(y,i);
        const auto gas=charged_gas(y);
        const auto osc=oscillator(y);
        const double scalar=w.e-y[RAD]-w.sheet-osc.energy-gas.energy;
        const double row[]={time,a,w.k,w.x,w.b,i,gas.comoving_rest,y[PHI],
            y[PI],y[H],w.dk*y[PI],w.extra_dk*y[PI],y[WAVE_TO_SHEET],
            y[SCALAR_TO_SHEET],y[LATE_SCALAR_TO_SHEET],y[ELECTRIC_WORK_A4],
            y[PSI_EM_WORK],y[PSI_PRESS_WORK],y[CHI_DRIVE_WORK],y[CHI_MASS_WORK],
            a3*scalar,y[EMITTED],y[RETURNED],y[SHELL_IN],y[SHELL_OUT],a3*w.e,y[SHELL_WORK],y[CHI_PRESS_WORK],osc.energy,y[RAD],gas.energy};
        trace.write(reinterpret_cast<const char*>(row),sizeof(row));
    };
    observe(0.);
"""
    source.write_text(replace_once(code, anchor, observer + anchor))
    binary = folder / "observe"
    subprocess.run(["g++", "-std=c++17", "-O3", "-ffp-contract=off", "-I", str(parent / "boost"),
                    str(source), "-o", str(binary)], check=True)
    return parent, binary


def capture(parent, binary, folder, cfl_factor=0.5):
    spec = json.loads((POL / "parent/parent/history/markers.json").read_text())
    config = json.loads((parent / "prior/envelope/ENVELOPE.json").read_text())["parameters"]["mass_4e12"]
    factor = spec["runs"]["dedicated_half"]["channel_fraction"]
    raw_path = folder / "radial.bin"
    wrapper = folder / "radial"
    tail = [2, spec["action"], parent / "boost/BOOST_TABLE.dat", 1, factor, raw_path]
    wrapper.write_text("#!/bin/sh\nexec " + shlex.quote(str(binary)) + ' "$@" ' +
                       shlex.join(list(map(str, tail))) + "\n")
    wrapper.chmod(0o755)
    # End beyond the first positive step so choosing the last preceding zero is unambiguous.
    config = dict(config, sample=0, cfl=config["cfl"] * cfl_factor, end=6.252)
    runpy.run_path(str(parent / "prior/coupled/joined.py"))["run"](wrapper, config)
    raw = np.fromfile(raw_path).reshape((-1, len(FIELDS)))
    positive = np.flatnonzero(raw[:, FIELDS.index("D")] > 0)
    if not positive.size or raw[0, 0] != 0 or not np.isfinite(raw).all() or np.any(np.diff(raw[:, 0]) <= 0):
        raise ValueError("Missing or invalid prebirth history")
    out = {name: raw[:positive[0], j].copy() for j, name in enumerate(FIELDS)}
    if np.any(out["D"] != 0) or np.any(out["work"] != 0):
        raise ValueError("Particle creation or electric work before selected endpoint")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cfl-factor", type=float, default=0.5)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        out = capture(*build(folder), folder, args.cfl_factor)
    np.savez(args.output, **out)
    print("Wrote", len(out["t"]), "states through shell time", out["t"][-1])


if __name__ == "__main__":
    main()
