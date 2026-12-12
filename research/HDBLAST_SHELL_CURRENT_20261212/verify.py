"""Run archived checks from a clean checkout or the independent study ZIP."""
from pathlib import Path
from hashlib import sha256
import os
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
TASKS={
    'bounds':[('impulse.py',),('endpoints.py',),('annuli.py',),('early/cost.py',),('early/early.py',),('early/spin.py',),('precursor.py',),('linear.py',),('tail.py',)],
    'patch':[('prepare.py',),('patch.py','base/base')],
    'histories':[('prepare.py',),('precursor.py','base/base'),('history.py',),('early/early.py','base/base')],
    'release':[('release/release.py',),('release/extend.py',),('release/spinor.py',)],
    **{key:[('current.py',key)] for key in ['bands','grids','controls','dense']}
}


def check(path):
    for line in path.read_text().splitlines():
        expected,filename=line.split('  ',1)
        if sha256((path.parent/filename).read_bytes()).hexdigest()!=expected:
            raise ValueError(filename)


if __name__=='__main__':
    for name in ['SHA256SUMS','design.sha256','release/design.sha256']:
        check(ROOT/name)
    for task in sys.argv[1:] or TASKS:
        for args in TASKS[task]:
            subprocess.run([sys.executable,'-I','-B',*args],cwd=ROOT,check=True,
                           env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
        print('Verified',task,flush=True)
