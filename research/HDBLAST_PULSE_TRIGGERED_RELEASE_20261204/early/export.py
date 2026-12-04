"""Regenerate the archived shell-frame forcing trace from the #216 source package."""

import argparse
import json
import math
from pathlib import Path
import runpy
import shlex
import tempfile

import numpy as np

UPSTREAM = "HDBLAST_EMITTER_INTERFERENCE_20261203"
COLUMNS = ("t", "a", "H", "wall_in", "wall_e", "wall_b", "K")


def select(raw, source_columns):
    indices = [source_columns.index(k) for k in COLUMNS]
    data = np.fromfile(raw, dtype=np.float64).reshape(-1, len(source_columns))
    # Include the first native time step at or beyond the registered cutoff.
    end = np.searchsorted(data[:, 0], .0032) + 1
    selected = np.asarray(data[:end, indices], dtype="<f8", order="C")
    if selected[-1, 0] < .0032 or np.any(np.diff(selected[:, 0]) <= 0):
        raise ValueError("Native trace did not cover the registered interval")
    return selected


def generate(research, out):
    module = runpy.run_path(str(research / UPSTREAM / "runs/run.py"))
    angles = json.loads((research / UPSTREAM / "runs/holdout.json").read_text())["selected_angles"]
    traces = {}
    with tempfile.TemporaryDirectory(prefix="hdblast-early-forcing-") as tmp:
        work = Path(tmp)
        parent, old, driver, cfg, wrapper, runner = module["build"](research, work)
        omega = old["TWO_MODE_SCALE"]
        columns = old["COLUMNS"] + parent["EXTRA"]
        binary = work / "trace.bin"
        command = work / "launch.sh"
        for grid in ("quad_mesh", "oct_mesh"):
            factor, cells = driver["METHODS"][grid]
            for name in ("center", "half_positive"):
                angle = angles[name]
                args = [3, omega, 0., binary, old["TWO_MODE_G1"]*math.sqrt(omega),
                        4*omega, 3*math.sqrt(omega), old["ISOLATED_FLUENCE"],
                        math.cos(angle), math.sin(angle)]
                command.write_text(wrapper.read_text().rstrip()+" "+shlex.join(list(map(str,args)))+"\n")
                command.chmod(0o700)
                settings = dict(cfg, end=.007, sample=0, cfl=cfg["cfl"]*factor,
                                early_cells=cfg["early_cells"]*cells, late_cells=cfg["late_cells"]*cells,
                                final_gauge_increment=2.5)
                runner(command, settings)
                traces[f"{grid}_{name}"] = select(binary, columns)
    np.savez_compressed(out, **traces)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True,
                        help="research/ inside the complete #216 checkout or extracted standalone")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    generate(args.research.resolve(), args.output)
