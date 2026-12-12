"""Repeat the autonomous pulse with zero transfer into wall radiation."""
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / 'HDBLAST_HEAT_RESPONSE_20261212'


def run(n, f, trace=False):
    for owner in (HERE, PRIOR):
        for line in (owner/'inputs.sha256').read_text().splitlines():
            digest, name = line.split("  ")
            if hashlib.sha256((HERE.parent/name).read_bytes()).hexdigest() != digest:
                raise ValueError("Input mismatch " + name)
    model = PRIOR.parent/'HDBLAST_AUTONOMOUS_SWITCH_20261212/switch.py'
    exp, _ = runpy.run_path(str(model))['inputs']()
    patch = (PRIOR/'receiver.patch').read_text()
    if patch.count('rate <= 0') != 1:
        raise ValueError('Unexpected input')
    # Allow the exact decoupling limit. With x(0)=0, g=sqrt(rate)=0
    # leaves x and r identically zero, and preserves the signed bulk port.
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/'solver.py'
        subprocess.run(['patch','-s','-F0','-o',str(path),str(model)], cwd=tmp,
                       input=patch.replace('rate <= 0','rate < 0'), text=True, check=True)
        march = runpy.run_path(str(path))['march']
    row = march(exp.source(f), exp.p, exp.port, n, -1, exp.gap, rate=0., trace=trace)
    if not (row['status']=='closed' and row['final_power']<1e-18 and
            row['min_gap']>0 and row['max_H']<0 and row['min_control']>0
            and row['x']==row['r']==0 and row['u']>0):
        raise ArithmeticError(row)
    return row


if __name__ == "__main__":
    n, f, path = sys.argv[1:]
    Path(path).write_text(json.dumps(run(int(n), int(f)), sort_keys=True,
                                     indent=2, allow_nan=False)+'\n')
