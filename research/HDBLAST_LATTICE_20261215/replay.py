"""Reproduce the finite-density calculations, with assertions enabled."""
import os
from pathlib import Path
import subprocess
import sys


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    root = Path(__file__).resolve().parent
    for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[key] = '1'
    for script in ('bounds.py', 'independent.py', 'dimer.py', 'noisy.py'):
        print('Checking', script, flush=True)
        subprocess.run([sys.executable, '-I', '-B', script], cwd=root, check=True)
    print('Finite-density calculations passed.')
