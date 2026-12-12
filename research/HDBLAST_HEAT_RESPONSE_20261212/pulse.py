"""Patch the archived receiver in memory via a temporary, checked source file."""
import json
from hashlib import sha256
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'HDBLAST_AUTONOMOUS_SWITCH_20261212'
RATES = (0.01, 0.03, 0.1, 0.3, 1., 3., 10., None)


def solver():
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ")
        if sha256((HERE.parent/name).read_bytes()).hexdigest() != digest:
            raise ValueError("Input mismatch " + name)
    switch = OLD/'switch.py'
    base = runpy.run_path(str(switch))
    experiment, _ = base['inputs']()
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/'solver.py'
        subprocess.run(['patch', '-s', '-F0', '-o', str(path), str(switch),
                        str(HERE/'receiver.patch')], check=True, cwd=tmp)
        method = runpy.run_path(str(path))['march']
    return experiment, method


def run(n, f, rate):
    exp, march = solver()
    t = march(exp.source(f), exp.p, exp.port, n, -1, exp.gap, rate=rate)
    if not (t['status'] == 'closed' and t['final_power'] < 1e-18 and t['min_gap'] > 0
            and t['max_H'] < 0 and t['min_rad'] >= -1e-12 and t['min_control'] > 0):
        raise ArithmeticError(('Review closure and positivity', n, f, rate, t))
    return {'f': f, 'rate': rate, 'tail': t}


if __name__ == '__main__':
    n, f, rate, out = sys.argv[1:]
    row = run(int(n), float(f), None if rate == 'control' else float(rate))
    Path(out).write_text(json.dumps(row, indent=2, sort_keys=True, allow_nan=False)+'\n')
