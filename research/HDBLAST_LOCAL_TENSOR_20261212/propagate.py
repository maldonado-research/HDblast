"""Recompute the moving interfaces and store only temporary receiver histories."""
import argparse
from hashlib import sha256
from pathlib import Path
import runpy

import numpy as np


HERE = Path(__file__).resolve().parent
STUDY = HERE.parent / "HDBLAST_TENSOR_ECHO_20261212"
PINS = {
    "tensor.py": "55c77c8d6822978005f1dca9910272fa2cb580acddfd42e51d91869052a3cd24",
    "radial/check.py": "6dc9ce1f34a140909248e356bd95d41469afb746794f0838ba7595a3566d3976",
    "inputs.sha256": "f6f6b9e675829aa6bc132698960fb8773b28aec4de407e9dce5203784dc78f6f",
}


def propagate(steps, p, sign, dest):
    for name, digest in PINS.items():
        if sha256((STUDY / name).read_bytes()).hexdigest() != digest:
            raise ValueError("Historical solver changed: " + name)
    stride = 512 if steps == 8192 else 256
    ell = np.arange(stride, 98305, stride) - 1
    m = steps // 32
    mod = runpy.run_path(str(STUDY / "radial/check.py"))
    background = runpy.run_path(str(STUDY / "tensor.py"))["background"]
    data = mod["gather"](steps, sign, p, m, background)
    data = data[:np.searchsorted(data[:, 8], .0167) + 2]
    evolve = mod["evolve"]
    # Replace only the final diagnostic to expose the full receiver trace.
    evolve.__globals__["measure"] = lambda t, h: dict(t=t, h=h)
    result = evolve(data, m, 6*m, ells=ell)
    if not all(np.isfinite(v).all() for v in result.values()):
        raise ArithmeticError("Nonfinite history or residual")
    np.savez(dest, steps=steps, p=p, sign=sign, ell=ell,
             **{k: result[k] for k in ("t", "h", "jump", "wall", "buffer",
                                       "rate_error", "cfl", "min_speed", "reach")})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("steps", type=int, choices=[2048, 4096, 8192])
    parser.add_argument("p", type=int, choices=[0, 1])
    parser.add_argument("sign", type=int, choices=[-1, 1])
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    propagate(**vars(args))
