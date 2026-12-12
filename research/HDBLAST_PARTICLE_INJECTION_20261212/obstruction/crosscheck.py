"""Reverse the optimization, pricing savings against routing the entire pulse to radiation."""
import json
from math import exp
from pathlib import Path
import runpy

import numpy as np
from scipy.integrate import solve_ivp


HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[1]
prepare = runpy.run_path(str(RESEARCH/"HDBLAST_PULSE_STORAGE_20261212/field/check.py"))["prepare"]


def cells(name, n):
    src = prepare(RESEARCH, name)[0]
    step = .0014/n
    grid = np.linspace(0, .0014, n+1)
    sol = solve_ivp(lambda s, y: src.matrix@y, (0, .0014), src.y0, rtol=1e-13, atol=1e-16,
                    max_step=.0014/512, method="DOP853", t_eval=grid)
    if not sol.success:
        raise ArithmeticError(sol.message)
    x = .5+.5*np.sum(sol.y**2, axis=0)
    if max(abs(x[i]-src(s)[0]/src.energy) for i, s in enumerate(grid)) > 1e-10:
        raise ArithmeticError("Oscillator solution differs")
    y0, y1 = 1.842-1e-10, 1.84202+1e-10
    phi = u = 0.
    for xl, xr in zip(x[:-1], x[1:]):
        high, low = min(1., xl+1e-9), xr-1e-9
        ghigh = high*y1
        y0 -= 1.12*step/low
        y1 -= .82*step/high
        glow = low*y0
        dt = step/glow
        force = 5500*min(.01323, 1.84202*.979*(1-low*low)*4.7**3/4.69**6)
        phi += dt*(u+dt*force/2)
        u += dt*force
        threshold = exp(-5500*phi)/ghigh-1e-10
        w = max(0., .978*y0*((xl-1e-9)**2-(xr+1e-9)**2)-1e-14)
        yield threshold, glow, 1e11*w


def assess(name, n, record):
    # Descending thresholds. A line at threshold i can cover every later entry j.
    threshold, g, weights = np.asarray(sorted(cells(name, n), reverse=True)).T
    paid = weights.astype("int64")
    savings = np.full((n, n), -10**14, dtype="int64")
    for i in range(n):
        cost = weights[i:]*np.sqrt(np.maximum(0., 1-1/(g[i:]*threshold[i])**2-1e-12))
        savings[i, i:] = np.cumsum(paid[i:]-cost.astype("int64"))
    prev = np.zeros(n+1, dtype="int64")
    results = []
    for count in range(1, 47):
        prev[:-1] = np.max(savings+prev[None, 1:], axis=1)
        results.append((paid.sum()-prev.max())/1e11)
    if str(n) in record["cases"][name]:
        official = record["cases"][name][str(n)]["costs"]
        if np.max(abs(np.array(results)-official)) > 2e-8:
            raise ArithmeticError("Savings and direct cost disagree")
    if n >= 2048 and (results[22] <= record["integrated_budget"] or results[36] <= record["crest_budget"]):
        raise ArithmeticError("Check precision of bounds")
    print(name, n, "lines 23 and 37", results[22], results[36])


if __name__ == "__main__":
    record = json.loads((HERE/"results.json").read_bytes())
    for resolution in (1024, 2048, 4096):
        for case in ("center", "half_positive"):
            assess(case, resolution, record)
