"""Reproduce the stationary comparisons, crossing checks and dynamics."""
from hashlib import sha256
from pathlib import Path
import os
import subprocess
import sys


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    root = Path(__file__).resolve().parent
    for line in (root/'SHA256SUMS').read_text().splitlines():
        digest, name = line.split('  ', 1)
        assert sha256((root/name).read_bytes()).hexdigest() == digest, name
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for script in ['stationary.py', 'independent.py', 'calibrated.py']:
        r = subprocess.run([sys.executable, '-I', '-B', script], cwd=root,
                           text=True, stdout=subprocess.PIPE, check=True, env=env)
        if script == 'stationary.py':
            rows=(root/'values.csv').read_text().splitlines()
            assert len(rows)==22 and rows == r.stdout.splitlines()[:22]
        print(r.stdout)
    print('All finite reservoir checks passed')


if __name__ == '__main__':
    main()
