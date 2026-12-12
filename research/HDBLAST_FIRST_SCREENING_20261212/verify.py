"""Run archived checks from a clean checkout or the independent study ZIP."""
from pathlib import Path
from hashlib import sha256
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
TASKS={
    'proofs':[('rise.py',),('peak.py',),('oscillator.py',),('startup.py',),('benchmark.py',)],
    'inputs':[('prepare.py',),('input.py','base/base/base')],
    'spin':[('spin.py',)],
    'volterra':[('validate.py',)],
    **{key:[('run.py',key)] for key in ['shell','changes','constant','integral']}
}


def check(path):
    for line in path.read_text().splitlines():
        expected,filename=line.split('  ',1)
        if sha256((path.parent/filename).read_bytes()).hexdigest()!=expected:
            raise ValueError(filename)


if __name__=='__main__':
    for name in ['SHA256SUMS','scope.sha256']:
        check(ROOT/name)
    for task in sys.argv[1:] or TASKS:
        for args in TASKS[task]:
            subprocess.run([sys.executable,'-I','-B',*args],cwd=ROOT,check=True,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        print('Verified',task,flush=True)
