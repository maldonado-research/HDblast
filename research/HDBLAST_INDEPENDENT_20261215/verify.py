"""Replay both numerical methods, the integer checks and the reference comparisons."""

import json
import os
from pathlib import Path
import re
from runpy import run_path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions for the research checks")
ROOT = Path(__file__).resolve().parent
PRIOR = ROOT.parent / "HDBLAST_SEPARATED_20261215"
sys.path.insert(0, str(ROOT))
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import absorb_twins
import checks
import levels
import switch
from basis import GAPS, LEVELS
from twoenv import Model
from packets import GRIDS, packets, quadrature


def reference():
    result = np.loadtxt(ROOT / "results.csv", delimiter=",", skiprows=1)
    gaps = np.genfromtxt(ROOT / "gaps.csv", delimiter=",", skip_header=1)
    shared = np.loadtxt(PRIOR / "gaps.csv", delimiter=",", skiprows=1)
    np.testing.assert_array_equal(result[:, 0], GAPS)
    np.testing.assert_array_equal(gaps[:, 0], GAPS)
    np.testing.assert_array_equal(
        gaps[np.isfinite(gaps[:, 4])][:, [0, 4]], shared[:, [0, 3]]
    )
    assert np.isnan(gaps[1:3, 4]).all()
    partial = result[:, 3:].reshape(len(GAPS), 2, 6)
    assert np.all(partial >= 0)
    assert np.all(partial[3:, :, 5] == 0) and np.all(partial[:3, :, 5] > 0)
    np.testing.assert_allclose(partial.sum(axis=2), gaps[:, 1:3], rtol=1e-14)
    np.testing.assert_allclose(gaps[:, 1:3].sum(axis=1), gaps[:, 3], rtol=1e-14)
    assert 5.96 < gaps[0, 3] / gaps[0, 4] < 5.98
    assert 0.349 < gaps[5, 3] / gaps[5, 4] < 0.351
    page = (ROOT.parent.parent / "site/independent/index.html").read_text()

    def embedded(key):
        match = re.search(
            '<script type="application/json" id="' + key + '">(.*?)</script>',
            page,
            re.S,
        )
        return np.array(json.loads(match[1]), float)

    np.testing.assert_array_equal(embedded("gaps"), gaps)
    np.testing.assert_array_equal(embedded("thresholds"), LEVELS[:, -1])
    return result[:, 1:]


def stationary():
    sinks = absorb_twins.main()
    model = Model(*GRIDS[-1][:-1], gaps=tuple(sinks))
    model.set_energy(5.0)
    k, r, t = model.sc
    # Remove B and keep the spectator in its ground state.
    n = len(model.v)
    for other in (0, n):
        outgoing = 0.0
        for block in (r, t):
            outgoing += (
                sum(abs(block[other, ::n, 0]) ** 2 * k[other, ::n].real)
                / k[other, 0].real
            )
        print("Isolated slab, spectator bit", other // n, "deficit", 1 - outgoing)
        if other == 0:
            assert abs(1 - outgoing) < 1e-11
        else:
            assert 0 < 1 - outgoing < 1e-4
    error = 0.0
    assert set(sinks) == {0.0, 0.15, 1.0}
    for gap, pair in sinks.items():
        R, T, P, _ = model.run(gap)
        diff = abs(P.sum(axis=1) - pair)
        error = max(error, max(diff))
        print("E=5, gap", gap, "projected", P.sum(axis=1), "sink differences", diff)
        assert abs(R + T + P.sum() - 1) < 2e-9
    print("Maximum direct absorber discrepancy", error)
    assert error < 1e-12


def packet_tests(ref):
    out = []
    for grid in GRIDS:
        for edge in (*LEVELS[:3, -1], None):
            x, w = np.array(list(quadrature(grid[-1], edge))).T
            np.testing.assert_allclose([w.sum(), w @ x], [1, 5], atol=1e-12, rtol=0)
        table, mon = packets(*grid)
        assert np.isfinite(table).all() and np.min(table) >= 0
        assert max(mon[:, 0]) < 2e-8
        assert np.max(abs(table.sum(axis=1) - 1)) < 2e-9
        out.append(table)
    for x in out[:-1]:
        diff = x - out[-1]
        print(
            "Resolution spread, free, individual, total guided",
            np.max(abs(diff[:, :2])),
            np.max(abs(diff[:, 2:])),
            max(abs(diff[:, 2:].sum(axis=1))),
        )
        assert np.max(abs(diff[:, :2])) < 2e-9
        assert np.max(abs(diff[:, 2:])) < 5e-12
    np.testing.assert_allclose(out[-1][:, :2], ref[:, :2], atol=2e-11, rtol=0)
    np.testing.assert_allclose(out[-1][:, 2:], ref[:, 2:], atol=2e-13, rtol=0)


def main():
    ref = reference()
    checks.certify()
    switch.certify()
    levels.main()
    stationary()
    packet_tests(ref)
    limits = run_path(str(PRIOR / "cascade.py"))["main"]()
    assert abs(limits["P_A"] - 8.66626976e-10) < 1e-17
    assert abs(limits["P_B"] - 1.12697968e-8) < 1e-16
    print(
        "Verified the counts, switch, currents, packet and limiting comparisons, and site."
    )


if __name__ == "__main__":
    main()
