"""Verify the after-crest study and its dependencies, preserving the adjacent study as archived."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys
import os

here = Path(__file__).resolve().parent
prior = here.parent/'HDBLAST_MANY_WAVES_20261213'


def run(path):
    print('Checking', path.name, flush=True)
    subprocess.run([sys.executable, '-I', '-B', path.name], cwd=path.parent, check=True,
                   env=dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1'))


if __name__ == '__main__':
    for row in (here/'SHA256SUMS').read_text().splitlines():
        digest, name = row.split('  ', 1)
        if sha256((here/name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    run(prior/'verify.py')
    for name in ("waves","pair","pressure","shoulder","decay","enclose","fractions_check","work","control"):
        run(here/(name+'.py'))
    print('All after-crest checks passed.')
