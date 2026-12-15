"""Regenerate the numerical comparisons and verify both copies of the chart data."""
import csv
import json
import os
import runpy
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
CHART = HERE.parents[1] / "site/feedback/index.html"


def compare(exe):
    @lru_cache(None)
    def solve(parent, fixed, mode=0, mesh=16, steps=800, end=.001):
        args = [exe, mesh, steps, parent, int(fixed), end, mode]
        data = subprocess.check_output(list(map(str, args)), text=True)
        values = np.loadtxt(data.splitlines(), delimiter=",")
        assert values.shape == (round(end * 1e5), 14) and np.isfinite(values).all()
        np.testing.assert_allclose(values[:, 4], np.arange(1, len(values) + 1) * 1e-5)
        return values

    ref = solve(0, False)
    ratios = []
    for mode in range(3):
        for fixed in (False, True):
            raw = solve(.01, fixed, mode)
            baseline = solve(0, fixed, mode) if mode == 2 else ref
            ratio = raw[:, [9, 6]] / baseline[:, [9, 6]]
            print("mode, fixed, D and B ratios, B/V, D, B, net V, reverse/forward",
                  mode, fixed, *ratio[-1], raw[-1, 6] / raw[-1, 8],
                  *raw[-1, [9, 6, 8]], raw[-1, 11] / raw[-1, 10])
            if mode < 2:
                ratios.append(ratio)
            if mode == 0 and not fixed:
                assert ratio[-1, 0] > 36 and ratio[-1, 1] > 2.5
            if mode:
                bounds = [.018, .010] if mode == 1 else [.0062, .0041]
                assert (np.abs(ratio - 1) < bounds).all()
            coarse = solve(.01, fixed, mode, mesh=8)
            slower = solve(.01, fixed, mode, steps=400)
            change = [np.abs(test[-1, 5:10] / raw[-1, 5:10] - 1).max()
                      for test in (coarse, slower)]
            print("Endpoint mesh and step sensitivity", *change)
            assert max(change) < .001
    print("Classical B/V, D and B", ref[-1, 6] / ref[-1, 8], *ref[-1, [9, 6]])
    with (HERE / "feedback.csv").open(encoding="utf-8") as stream:
        header, *rows = csv.reader(stream)
    assert header == ("n,bare_count,bare_energy,fixed_count,fixed_energy,"
                      "limited_bare_count,limited_bare_energy,limited_fixed_count,"
                      "limited_fixed_energy").split(",")
    embedded = CHART.read_text(encoding="utf-8").split(
        '<script type="application/json" id="feedback">')[1].split("</script>")[0]
    assert json.loads(embedded) == rows
    np.testing.assert_allclose(np.array(rows, float), np.column_stack([ref[:, 4], *ratios]),
                               rtol=2e-8, atol=1e-12)
    print("Matched 100 times, 800 ratios and the embedded page data")
    physical = runpy.run_path(str(HERE / "physical.py"))
    ix = np.rint(np.array(physical["TIMES"]) * 1e5).astype(int) - 1
    for (parent, fixed), alternative in physical["main"]().items():
        full = solve(parent, fixed, end=.002)[ix, 5:10]
        diff = abs(full / alternative - 1).max(axis=1)
        print("Independent moment differences", parent, fixed, diff)
        assert max(diff) < .001
        if parent == 1:
            assert full[2, 4] > 58 * ref[-1, 9] and full[2, 1] > 3.1 * ref[-1, 6]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for script in ("optical.py", "scales.py", "response.py", "count.py", "spin.py"):
        subprocess.run([sys.executable, "-I", "-B", HERE / script], check=True)
    pulse = runpy.run_path(str(HERE / "window.py"))["main"]()
    direct = runpy.run_path(str(HERE / "window_verify.py"))["main"]()
    np.testing.assert_allclose(pulse, direct, rtol=1e-6, atol=0.)
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "pairs"
        subprocess.run(["g++", "-std=c++17", "-O3", HERE / "pairs.cpp", "-o", path],
                       check=True)
        compare(path)
