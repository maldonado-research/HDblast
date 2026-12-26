"""Build oblique.pdf from the adjacent transport.py and oblique.tex with XeLaTeX."""
from pathlib import Path
import os
import runpy
import subprocess

here = Path(__file__).resolve().parent
work = here/'work'
dt = .00278787984464


def curves(n=768):
    model = runpy.run_path(str(here.parent/'transport.py'))
    solve, beam = model['solve'], model['Beam']
    ref = solve(beam('pulse',0.),n=n)[1][-1].integral
    response = []
    for i in range(41):
        d = i*.01/40
        x = solve(beam('pulse',d),n=n)[1][-1]
        response.append((100*d,100*(x.integral/ref-1)))
    gate = [(.49+.001*i,100*model['gate'](.49+.001*i)[0]) for i in range(241)]
    ages = [2.2+.01*i for i in range(261)]
    radial = solve(beam('pulse',0.),ages,n=n)[1]
    waves = []
    for d in (dt,.01):
        trial = solve(beam('pulse',d),ages,n=n)[1]
        waves.append([(x.t,100*(x.flux/b.flux-1)) for b,x in zip(radial,trial,strict=True)])
    return dict(response=response,gate=gate,targetwave=waves[0],highwave=waves[1])


def coordinates(values):
    return ''.join(chr(92)+"def"+chr(92)+key+'{'+ ' '.join(
        f'({x:.8f},{y:.8f})' for x,y in pts)+'}\n' for key,pts in values.items())


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    os.chdir(here)
    work.mkdir(exist_ok=True)
    for name in ('TMPDIR','TEXMFVAR','TEXMFCACHE','XDG_CACHE_HOME','TEXMFCONFIG'):
        os.environ[name] = str(work)
    os.environ.update(SOURCE_DATE_EPOCH='1798243200',FORCE_SOURCE_DATE='1',TZ='UTC')
    (work/'curves.tex').write_text(coordinates(curves()))
    for _ in range(2):
        run = subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode',
                              '-output-directory=work','-halt-on-error','oblique.tex'],
                             stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        message = run.stdout.decode('utf-8','replace')
        if run.returncode:
            raise SystemExit(message[-1500:])
    for line in message.splitlines():
        if any(k in line for k in ('Warning','Overfull','Missing character','Output written')):
            print(line)
    (here/'oblique.pdf').write_bytes((work/'oblique.pdf').read_bytes())
