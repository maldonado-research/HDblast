"""Apply a causal angular response to the existing donor drive at every RK stage."""
import argparse
from hashlib import sha256
from pathlib import Path
import runpy

import numpy as np
from scipy.interpolate import CubicSpline


HERE = Path(__file__).resolve().parent
LOCAL = HERE.parent / "HDBLAST_LOCAL_TENSOR_20261212"
ORDERS = np.arange(192, 49153, 192) - 1


def load():
    for name, digest in {
        "propagate.py": "f2af4d62d39a7cb09c1909fba77700fab69913959f74c27f3d1eb331e2b642ee",
        "response.py": "7ccb4ba5602c3887891ff6b888423e740856e68bfe39fa5ead9869eeca545604",
        "weights.py": "362998eaa2d7fa504d488228b4f2f87d17e082c6a8ea807875e28d0955dcc3c4",
    }.items():
        if sha256((LOCAL/name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    pinned = runpy.run_path(str(LOCAL/"propagate.py"))
    study = pinned["STUDY"]
    for name, digest in pinned["PINS"].items():
        if sha256((study/name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    return study


def calculate(steps, p, sign, output):
    root = load()
    path = root/"radial/check.py"
    solver = runpy.run_path(str(path))
    base = runpy.run_path(str(root/"tensor.py"))["background"]
    meta = {}

    def background(*args, **kwargs):
        table = base(*args, **kwargs)
        meta["onset"] = table["target"]*(1-table["taper"])
        return table

    m = steps//32
    data = solver["gather"](steps, sign, p, m, background)
    data = data[:np.searchsorted(data[:, 8], .0167)+2]
    start = meta["onset"]
    if not data[0, 0] < start < data[-1, 0] or min(data[:, 1]) < 4.66:
        raise ValueError("Check clock and radius bounds")
    primitive = CubicSpline(data[:, 0], 1/data[:, 1]).antiderivative()
    origin = primitive(start)

    def clock(s):
        return max(0., float(primitive(s)-origin))

    if not clock(data[-1, 0]) < .0112/4.66:
        raise ValueError("Review angular sampling")
    src = path.read_text()
    anchor = "Ji[:, -1] + pressure)"
    if src.count(anchor) != 1:
        raise ValueError("Changed drive")
    adapted = src.replace(anchor, "Ji[:, -1] + pressure*np.cos(speed*clock(s)*freq))")
    n0 = np.array([191, 1919, 9599, 24575, 49151])
    ns = dict(__name__="adapted", __file__=str(path), clock=clock, speed=0., freq=n0+1)
    exec(compile(adapted, str(path), "exec"), ns)
    ns["measure"] = solver["evolve"].__globals__["measure"] = lambda t, h: dict(t=t, h=h)
    reference = solver["evolve"](data, m, 6*m, ells=n0)
    trial = ns["evolve"](data, m, 6*m, ells=n0)
    np.testing.assert_array_equal(reference["h"], trial["h"])
    orders = ORDERS[1::2] if steps == 8192 else ORDERS
    ns.update(speed=.5, freq=orders+1)
    out = ns["evolve"](data, m, 6*m, ells=orders)
    if not all(np.isfinite(x).all() for x in out.values()):
        raise ArithmeticError("Nonfinite output")
    np.savez(output, steps=steps, p=p, sign=sign, ell=orders, speed=.5,
             onset=start, eta_end=clock(data[-1, 0]), min_R=min(data[:, 1]),
             frozen_error=np.max(abs(reference["h"]-trial["h"])),
             **{k: out[k] for k in ("t", "h", "jump", "wall", "buffer", "rate_error", "cfl")})


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("steps", type=int, choices=(2048, 4096, 8192))
    ap.add_argument("p", type=int, choices=(0, 1))
    ap.add_argument("sign", type=int, choices=(-1, 1))
    ap.add_argument("output", type=Path)
    calculate(**vars(ap.parse_args()))
