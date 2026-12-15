"""Verify analytic inputs, numerical cross-checks and chart data."""
import csv
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TIMING = HERE.parent / "HDBLAST_TIMING_20261215"
SITE = HERE.parents[1] / "site/resolution/index.html"
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[k] = "1"


def rows(name):
    with (HERE / name).open(newline="") as f:
        return list(csv.DictReader(f))


def compare():
    bins = {float(r["cut"]): r for r in rows("bins.csv") if r["cut"] != "B"}
    checked = 0
    for row in rows("projection.csv"):
        b = bins.get(float(row["s"]))
        if b is None:
            continue
        for name, field, scale in [
            ("plus", "conditional_plus", 1),
            ("minus", "conditional_minus", 1),
            ("ratio", "plus_over_minus", 1),
            ("minus_plus", "difference_ppm", 1e6),
            ("incident_plus", "plus_per_eta", 1e8),
            ("incident_minus", "minus_per_eta", 1e8),
        ]:
            estimate = float(row[name]) * scale
            assert float(b[field+"_lo"]) < estimate < float(b[field+"_hi"]), (row, field)
            checked += 1
    assert checked >= 126
    print(checked, "independent estimates within enclosures")
    chart = SITE.read_text().split('id="design">')[1].split('</script>')[0]
    table = [[r["test"], *[float(x) for x in list(r.values())[1:]]] for r in rows("design.csv")]
    assert len(table) == 28 and json.loads(chart) == table
    print("Chart and 28 tabulated settings agree")


def phase():
    import numpy as np
    model = runpy.run_path(str(HERE / "projector.py"))["build"]()
    s, w = model.rule(64)
    f = w @ np.exp(12.65j*(s-1))
    g = w @ np.exp(25.3j*(s-1))
    angles = np.angle(f*f*g.conj())
    np.testing.assert_allclose(angles, [.22250753, -.22386471], atol=2e-8, rtol=0)
    print("Bispectral phases", angles)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    compare()
    phase()
    steps = ["basis", "bins", "sample_bounds", "phase", "inverse", "projector",
             "design", "audit", "recoil"]
    for script in [TIMING/"certificate.py"] + [HERE/(s+".py") for s in steps]:
        print("Checking", script.name, flush=True)
        subprocess.run([sys.executable, "-I", "-B", script.name], cwd=script.parent, check=True)
    print("All checks passed")
