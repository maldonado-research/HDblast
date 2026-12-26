"""Build steering.pdf from the simulation rows and analytic control curves."""
import csv
from math import cbrt, cos, exp, pi, sin
import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
work = here/'work'


def relaxed(s, tau=.005):
    """Evaluate the three driven segments and the decaying tail."""
    value = 0.
    for start, end, mid, first, second in ((.52,.60,.375,-.5,.125),
                                            (.60,.635,1.,0.,0.),
                                            (.635,.697,.375,.5,.125)):
        if s <= start:
            return value
        t = min(s, end)-start
        omega = pi/(end-start)
        steady = initial = mid
        for k,coef in ((1, first), (2, second)):
            b = k*omega*tau
            angle = k*omega*t
            initial += coef/(1+b*b)
            steady += coef*(cos(angle)+b*sin(angle))/(1+b*b)
        value = steady + (value-initial)*exp(-t/tau)
    return value*exp(-max(s-.697,0.)/tau)


def taper(i):
    t = i*pi/400
    u, v = sin(t)**6, cos(t)**6
    u,v = u/(u+v),v/(u+v)
    if i == 0 or i == 200:
        return (0. if i == 0 else 1.25, 0.)
    return u+(cbrt(u)+1-cbrt(v))/8, 1/(1+(u**(-2/3)+v**(-2/3))/24)


def coords(points):
    return ' '.join(f'({x:.9f},{y:.9f})' for x,y in points)


def data():
    with (here.parent/'results.csv').open() as file:
        rows = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(file)]
    group = {(r['delay'],r['tau'],r['delta']):r for r in rows if r['beta']==.125}
    base = group[0,0,0]
    assert rows[0] == base

    def pct(kind, tau, key='late', delta=.004):
        return 100*(group[kind,tau,delta][key]/base[key]-1)

    def percent(y):
        return f'${y:+.3f}$'+r'\%'

    out = {}
    for name,taps in (('traceA',[(0,1),(.12,3)]), ('traceB',[(.06,3),(.18,1)])):
        out[name] = coords((i, sum(w*relaxed(.5+i/1000-d)/4 for d,w in taps))
                           for i in range(0,421,2))
    out['shapeplot'] = coords(taper(i) for i in range(201))
    out['kernelplot'] = coords((i/100,.625+.375*cos(pi*i/100)) for i in range(401))
    for kind,name in enumerate(('decayplot','pureplot')):
        out[name] = coords([(0,pct(0,0))] + [(1000*t,pct(kind,t)) for t in
                                             (.005,.01,.02,.04,.0628,.08)])
    out['lateA'],out['lateB'] = [percent(pct(i,.005)) for i in (2,3)]
    out['shortA'],out['shortB'] = [percent(pct(i,0)) for i in (4,5)]
    out['gap'] = f'{pct(2,.005)-pct(3,.005):.3f}'
    out['delayA'],out['delayB'] = [percent(pct(i,.04)) for i in (0,1)]
    out['gain'] = percent(pct(0,.005,delta=.005))
    out['enter'] = percent(pct(0,.005,key='heat',delta=.005))
    out['changeA'],out['changeB'] = [f'{pct(i,.005):.9f}' for i in (2,3)]
    out['firstlate'] = ' & '.join(f'{r["late"]*1e7:.5f}' for r in
                                  (base,group[2,.005,.004],group[3,.005,.004]))
    out['energyrows'] = '\n'.join(
        ' & '.join([label]+[f'{r[key]:.7f}' for r in
                            (base,group[2,.005,.004],group[3,.005,.004])]
                   + [percent(pct(i,.005,key)) for i in (2,3)])+r'\\'
        for label,key in (('Input','heat'),('Work','work'),('Stored','energy')))
    out['timesrows'] = '\n'.join(
        ' & '.join([f'{t:.3f}']+[percent(pct(i,t,key)) for i in (2,3)
                                 for key in ('early','late')])+r'\\'
        for t in (0,.005,.01,.02))
    return ''.join(r'\def'+'\\'+key+'{'+val+'}\n' for key,val in out.items())


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    os.chdir(here)
    work.mkdir(exist_ok=True)
    for name in ('TMPDIR','TEXMFVAR','TEXMFCACHE','XDG_CACHE_HOME','TEXMFCONFIG'):
        os.environ[name] = str(work)
    os.environ.update(SOURCE_DATE_EPOCH='1798243200',FORCE_SOURCE_DATE='1',TZ='UTC')
    (work/'curves.tex').write_text(data())
    for _ in range(2):
        run = subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode',
                              '-output-directory=work','-halt-on-error','steering.tex'],
                             stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        message = run.stdout.decode('utf-8','replace')
        if run.returncode:
            raise SystemExit(message[-1500:])
    for line in message.splitlines():
        if any(k in line for k in ('Warning','Overfull','Missing character','Output written')):
            print(line)
    (here/'steering.pdf').write_bytes((work/'steering.pdf').read_bytes())
