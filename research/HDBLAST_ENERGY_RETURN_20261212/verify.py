"""Run archived checks from a clean checkout or the independent study ZIP."""
from pathlib import Path
from hashlib import sha256
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
TASKS={
    'inputs':[('extract.py',),('spectrum.py',)],
    'bounds':[('return_bound.py',),('pressure.py',),('transport.py',),('filament.py',),('short.py',)],
    'control':[('legacy.py',),('compare.py',)],
    'traces':[('traces.py',)],
    'spin':[('recross.py',)],
    **{key:[('evolve.py',key)] for key in ['baseline','step','nodes','joint']}
}


def check(path):
    for line in path.read_text().splitlines():
        expected,filename=line.split('  ',1)
        if sha256((path.parent/filename).read_bytes()).hexdigest()!=expected:
            raise ValueError(filename)


if __name__=='__main__':
    for name in ['SHA256SUMS','scope.sha256']:
        check(ROOT/name)
    subprocess.run([sys.executable,'-I','-B','prepare.py'],cwd=ROOT,check=True)
    for task in sys.argv[1:] or TASKS:
        for args in TASKS[task]:
            subprocess.run([sys.executable,'-I','-B',*args],cwd=ROOT,check=True,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        print('Verified',task,flush=True)
