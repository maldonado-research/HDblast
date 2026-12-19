"""Build receiver.pdf entirely offline. Python with NumPy and XeLaTeX."""
from pathlib import Path
import os,math,subprocess,sys
here=Path(__file__).resolve().parent
os.chdir(here)
tmp=here/'work';tmp.mkdir(exist_ok=True)
for name in ('TMPDIR','TEXMFVAR','TEXMFCACHE','XDG_CACHE_HOME','TEXMFCONFIG'):
    os.environ[name]=str(tmp)
os.environ.update(SOURCE_DATE_EPOCH='1797681600',FORCE_SOURCE_DATE='1',TZ='UTC')
exec(Path('figures.py').read_text())
for _ in range(1 if 'quick' in sys.argv else 2):
    with Path('pass.log').open('wb') as fh:
        res=subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','receiver.tex'],stdout=fh,stderr=subprocess.STDOUT)
    if res.returncode:
        print(Path('pass.log').read_text()[-1600:]);raise SystemExit(1)
for line in Path('pass.log').read_text().splitlines():
    if any(w in line for w in ('Warning','Underfull','Overfull','Missing character','Output written','Undefined','Error')):
        print(line)
