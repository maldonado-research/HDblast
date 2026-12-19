"""From the repository run python3 -IB brief/build.py. See requirements.txt."""
from pathlib import Path
import os
import subprocess
import sys

here = Path(__file__).resolve().parent
os.chdir(here)
work = here / 'work'
work.mkdir(exist_ok=True)
for name in ('TMPDIR', 'TEXMFVAR', 'TEXMFCACHE', 'XDG_CACHE_HOME', 'TEXMFCONFIG'):
    os.environ[name] = str(work)
os.environ.update(SOURCE_DATE_EPOCH='1797681600', FORCE_SOURCE_DATE='1',
                  TZ='UTC', OPENBLAS_NUM_THREADS='1')
sys.path[:0] = [str(here), str(here.parent)]
import figures

figures.generate(work)
for _ in range(2):
    run = subprocess.run(['xelatex', '-no-shell-escape', '-interaction=nonstopmode',
                          '-output-directory=work', '-halt-on-error', 'reception.tex'],
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    message = run.stdout.decode('utf-8', 'replace')
    if run.returncode:
        print(message[-1800:])
        raise SystemExit(run.returncode)
for line in message.splitlines():
    if any(k in line for k in ('Warning', 'Overfull', 'Missing character',
                               'Output written', 'Undefined', 'Error')):
        print(line)
(here / 'reception.pdf').write_bytes((work / 'reception.pdf').read_bytes())
