"""Check low-energy closure using integrated work, heat and coupling on 16 intervals."""
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import simpson


def bounds(tail, pieces=16):
    """Compute the bounds in literature.md without sampling controller velocity."""
    if tail["prescribed"] or "switch_norm2" not in tail:
        raise ValueError("Requires autonomous motion and the resistive load")
    K, target, p = tail["energy"], tail["target"], tail["taper"]
    s, Z, work, h, S, incident, D = tail["history"].T[[0, 5, 8, 9, 12, 21, 22]]
    w = tail["eta"] * incident + S
    r = np.clip((target - Z) / (p * target), 0, 1)
    norm = 900*r**4*(1-r)*(1+h)*(D/(p*target))**2 / (1+3*r+6*r**2)
    loss = (1-h)/(1+h) * w**2
    # Round each intended cut down to a solver node. Motion before the first is free.
    edges = np.linspace((1-p)*target, s[-1], pieces+1)
    idx = np.searchsorted(s, edges, side="right") - 1
    if np.min(np.diff(idx)) < 2:
        raise ValueError("Increase the time resolution")
    speed = np.sqrt(1+work[idx]/K)
    variation = []
    for i, j in zip(idx[:-1], idx[1:]):
        grid = slice(i, j+1)
        J = simpson(norm[grid], x=s[grid])
        H = simpson(loss[grid], x=s[grid])
        variation.append(np.sqrt(H*J)/(2*K))
    floor = (speed[:-1] + speed[1:] - variation)/2
    if not np.all(floor > 0):
        raise ArithmeticError("Inconclusive sign test")
    lower = (s[idx[0]] + floor @ np.diff(s[idx]))/target
    return float(np.min(floor)), float(lower)


if __name__ == "__main__":
    model = runpy.run_path(str(Path(__file__).with_name("switch.py")))
    exp, _ = model["inputs"]()
    for f in (model["NEG"], *model["NEAR"]):
        tail = model["march"](exp.source(f), exp.p, exp.port, 4096, -1, exp.gap,
                              energy=.001, trace=True)
        v, z = bounds(tail)
        print(f"f={f}  velocity floor={v:.6f}  Z(T)/Zf floor={z:.6f}", flush=True)
        if not z > 1:
            raise ArithmeticError("Inconclusive closure test")
