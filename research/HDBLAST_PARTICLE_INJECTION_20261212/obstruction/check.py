"""Lower-bound the energy left outside the scalar for any placement of fixed lines."""
import argparse
from itertools import combinations
import json
from math import exp, sqrt
from pathlib import Path
import runpy

import numpy as np
from scipy.linalg import expm


SCALE = 10**11
END = .0014
MU = 9.388
CAP = .01323
A0 = 4.7
KAPPA = 5500.
COUNT = 46


def optimize(weights, gl, lower, count):
    """Least rounded residual for at most k lines, k=1,...,count, in the cell relaxation."""
    idx = np.argsort(lower, kind="stable")
    w, g, line = weights[idx], gl[idx], lower[idx]
    n = len(w)
    # Column j prices a line set at threshold j. Only rows i <= j are eligible.
    v2 = 1-1/(g[:, None]*line[None, :])**2
    loss = np.sqrt(np.maximum(0., v2-1e-12))
    cents = np.floor(SCALE*w[:, None]*loss).astype(np.int64)
    prefix = np.zeros((n+1, n), dtype=np.int64)
    np.cumsum(cents, axis=0, out=prefix[1:])
    # cost[i,j] is the full charge for assigning cells i,...,j to one line.
    cost = prefix[1:].diagonal()[None, :]-prefix[:-1]
    impossible = 10**15
    cost[np.tril_indices(n, -1)] = impossible
    prompt = np.floor(SCALE*w).astype(np.int64)
    tail = np.r_[np.cumsum(prompt[::-1])[::-1], 0]
    best = np.full(n+1, impossible, dtype=np.int64)
    best[0] = 0
    result = []
    for _ in range(count):
        best[1:] = np.min(best[:-1, None]+cost, axis=0)
        result.append(np.min(best+tail))
    return np.array(result)/SCALE


def small_test():
    # Includes tied thresholds and a bin best left to prompt radiation.
    g = np.array([1.61, 1.25, 1.26, 1.71, 1.30, 1.55, 1.05])
    l = np.array([.61, .78, .78, .58, .74, .63, .93])
    w = np.array([.17, .06, .12, .03, .18, .14, .003])
    best = optimize(w, g, l, 4)
    for k, trial in enumerate(best, 1):
        def direct(lines):
            q = np.asarray(lines)
            v = np.sqrt(np.maximum(0., 1-1/(g[:, None]*q)**2))
            return w@np.where(q < l[:, None], 1., v).min(axis=1)
        brute = min(map(direct, combinations(np.unique(l), k)))
        if not -1e-12 <= brute-trial <= 2e-7:
            raise ArithmeticError("Optimized partition disagrees with exhaustive search")


def envelope(source, cells):
    grid = np.linspace(0., END, cells+1)
    x = np.array([source(t)[0]/source.energy for t in grid])
    # Second evaluation directly exponentiates the real oscillator generator.
    modes = expm(grid[:, None, None]*source.matrix)@source.y0
    discrepancy = np.max(abs(x-(.5+.5*np.sum(modes**2, axis=1))))
    if discrepancy > 1e-11 or x.min() < .5691 or np.any(np.diff(x) > 1e-12):
        raise ArithmeticError("Source history mismatch")
    # Enlarge each node enclosure and allow vanishing weights on very quiet cells.
    low, high = np.maximum(.5, x-1e-9), np.minimum(1., x+1e-9)
    ds = END/cells
    left, right = high[:-1], low[1:]
    yl = 1.842-1.12*np.cumsum(ds/right)-1e-10
    yh = 1.84202-.82*np.r_[0., np.cumsum(ds/left)[:-1]]+1e-10
    gl, gh = yl*right, yh*left
    if min(yl) <= 1.80 or max(yh) >= 1.89 or min(gl) <= 1.:
        raise ArithmeticError("Redshift continuation failed")

    # Lower energy per cell. Upper density and duration for the displacement bound.
    w = np.maximum(0., .978*yl*(low[:-1]**2-high[1:]**2)-1e-14)
    emax = np.minimum(CAP, 1.84202*.979*(1-right**2)*A0**3/4.69**6)
    dt = ds/gl
    du = KAPPA*emax*dt
    phihi = np.cumsum((np.cumsum(du)-.5*du)*dt)
    threshold = np.exp(-KAPPA*phihi)/gh-1e-10
    if dt.sum() >= END or phihi[-1] >= .0012 or min(threshold) <= 0:
        raise ArithmeticError("Time or scalar envelope escaped")
    bounds = optimize(w, gl, threshold, COUNT)
    return dict(costs=bounds.tolist(), duration_upper=dt.sum(), field_upper=phihi[-1],
                weight_lower=w.sum(), source_difference=discrepancy, last_x=x[-1])


def calculate(research):
    small_test()
    prepare = runpy.run_path(str(research/"HDBLAST_PULSE_STORAGE_20261212/field/check.py"))["prepare"]
    bounce = (A0-2*MU/A0)/4
    crest = A0**3*(CAP-.01272)
    # Integrate the maximum possible recovery of H^2 during further contraction.
    limit = .092
    ac = 2*limit+sqrt(4*limit**2+2*MU)
    recoverable = (ac**-2-A0**-2)-MU*(ac**-4-A0**-4)-8*limit/3*(ac**-3-A0**-3)
    infall = .01148
    if not 0 < recoverable < infall**2 or not sqrt(2*MU) < ac < A0:
        raise ArithmeticError("Recovery bound failed")
    cases = {}
    for name in ("center", "half_positive"):
        src, duration, radius, alpha, front, initial = prepare(research, name)
        energy = src.energy
        bs = sqrt(1+radius**2)*exp(alpha)-2*energy/radius**2
        floor = initial-1.5*energy*bs
        g0 = bs/(front["a"]*(1+front["H"]))
        if not (src.fraction == .5 and .978 < energy < .979 and duration > END
                and 1.842 < g0 < 1.84202 and floor > MU and initial == A0**2
                and -.000046 < front["H"] < -.000045 and 4.69999 < front["a"] <= A0
                and radius == .999*A0 and sqrt(1+1/(4*MU))-1 < CAP):
            raise ArithmeticError("Calibrated input left the assumed range")
        case = dict(initial_g=g0, mu_floor=floor, first_H=front["H"])
        for cells in (1024, 2048):
            case[str(cells)] = envelope(src, cells)
        values = case["2048"]["costs"]
        if .000045+case["2048"]["weight_lower"]/A0**3-.007*END <= infall:
            raise ArithmeticError("Infall estimate failed")
        if values[10] <= bounce or values[22] <= limit or values[36] <= crest:
            raise ArithmeticError("Expected exclusions did not hold")
        cases[name] = case
    return dict(bounce_budget=bounce, crest_budget=crest, cases=cases,
                integrated_budget=limit, infall_lower=infall, recoverable_squared=recoverable)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(calculate(args.research), indent=2, sort_keys=True, allow_nan=False)+"\n")
