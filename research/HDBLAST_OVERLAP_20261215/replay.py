"""Replay the population bounds, emission models and expansion examples."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SITE = ROOT.parents[1] / "site/overlap/index.html"


def chart():
    page = SITE.read_text(encoding="utf-8")
    for table, size in [("limits", 45), ("shell", 90), ("crossover", 11)]:
        with (ROOT / (table + ".csv")).open(newline="") as f:
            rows = list(csv.reader(f))[1:]
        marker = f'<script type="application/json" id="{table}">'
        assert page.count(marker) == 1
        block = page.split(marker)[1].split("</script>")[0]
        assert len(rows) == size and json.loads(block) == rows, table
        print(size, "chart rows match", table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[key] = "1"
    chart()
    for test in ("limits", "audit", "pairs", "pairs_check", "coherent", "unitarity", "vertex", "connection",
                 "connection_check", "leakage", "spectrum", "stress", "cold", "cold_check",
                 "crossover_check", "warm", "split", "split_check", "first", "initial_bound",
                 "cooling", "cooling_check", "delay", "shell"):
        print("Checking", test, flush=True)
        subprocess.run([sys.executable, "-I", "-B", test + ".py"], cwd=ROOT, check=True)
    print("All checks passed")
