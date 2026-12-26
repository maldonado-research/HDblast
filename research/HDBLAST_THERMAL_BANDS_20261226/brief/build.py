"""Rebuild bands.pdf with Python 3.12, XeLaTeX and cases.csv and gradual.csv."""
import csv
from math import asin, cbrt, degrees, exp, pi, sin, sqrt
import os
from pathlib import Path
import subprocess

here = Path(__file__).resolve().parent
work = here/'work'
old = .00278787984464
settings = [0.,old,.0035,.0036,.005]


def rows():
    with (here.parent/'cases.csv').open() as file:
        return {(int(row['scale']),float(row['delta'])):
                {k:float(v) for k,v in row.items()} for row in csv.DictReader(file)}


def gate(s):
    if s<=.52 or s>=.697:
        return 0.
    if .60<=s<=.635:
        return 1.
    return sin(pi*((s-.52)/.16 if s<.6 else (.697-s)/.124))**4


def angles(s):
    e = 1.8
    A = sqrt(1+e*e)
    g = 3*A/e-e/A
    sigma0 = (A-sqrt(A*A-8/e**2))/(2*e)
    sigma = g/(8+(g/sigma0-8)*exp(g*s))
    J = sigma*(g-8*sigma)
    w = 1.01*J/(800*(sigma/.10278215)**2.5)
    d = .0036*gate(s)
    q = (d*(2-d))**1.5
    return degrees(asin(cbrt(q))),degrees(asin(cbrt(q+w)))


def plot_data():
    angles_by_time = [(i/1000,*angles(i/1000)) for i in range(490,731)]
    inner = [(t,i) for t,i,_ in angles_by_time]
    outer = [(t,o) for t,_,o in angles_by_time]
    def coords(points):
        return ' '.join(f'({x:.8f},{y:.8f})' for x,y in points)
    return dict(innerangles=coords(inner),outerangles=coords(outer),
                ribbon=coords(inner+outer[::-1]))


def data():
    table = rows()
    radial = table[0,0]
    base = table[5,0]
    high = table[5,.0036]

    def change(d,k='late',ref=radial):
        return 100*(table[5,d][k]/ref[k]-1)

    def pct(x,places=3):
        return f'{abs(x):.{places}f}'+r'\%'

    out = plot_data()
    out.update(gainlow=pct(change(.0035)),gainhigh=pct(change(.0036)),
               gainown=pct(change(.0036,ref=base)),lowown=pct(change(.0035,ref=base)),
               middle=pct(change(.00359)),denlower=pct(change(.0036,'density')),
               denhigher=pct(change(.0036,'density',base)))

    with (here.parent/'gradual.csv').open() as file:
        ramp = {float(r['delta']):r for r in csv.DictReader(file)}
    def gradual(d,k='late'):
        return pct(100*(float(ramp[d][k])/float(ramp[0][k])-1))
    out.update(ramplow=gradual(.0036),ramphigh=gradual(.004),rampearly=gradual(.004,'early'))

    bars = []
    for d,y in zip(settings,[45,35,25,15,5],strict=True):
        value = change(d)
        color = 'tide' if value>=0 else 'ember'
        bars.append(rf'\node[anchor=east] at (-.5,{y})'+'{'+pct(d*100)+'};')
        bars.append(rf'\fill[{color}] (0,{y-2.7}) rectangle ({value:.8f},{y+2.7});')
        bars.append(rf'\node[anchor=west,fill=white,text={color},font=\small\sffamily\bfseries] '
                    rf'at ({max(value,0)+.34:.8f},{y})'+'{$'+f'{value:+.3f}'+r'$\%};')
    out['chartbars'] = '\n'.join(bars)

    pairs = []
    for d,y in zip(settings[1:-1],[29,17,5],strict=True):
        pairs.append(rf'\node[anchor=east] at (-4.5,{y})'+'{'+pct(d*100)+'};')
        for name,color in [('early','ember'),('late','tide')]:
            v = change(d,name)
            pairs.append(rf'\fill[{color}] (0,{y-4}) rectangle ({v:.8f},{y+4});')
            pairs.append(r'\node[text=white,font=\small\sffamily\bfseries] '
                         rf'at ({v/2:.8f},{y})'+'{$'+f'{v:+.2f}'+r'$\%};')
    out['pairedrows'] = '\n'.join(pairs)

    balance = []
    for key,label in [('heat','Received energy'),('work','Expansion work'),('energy','Stored energy')]:
        values = [f'{row[key]:.6f}' for row in (radial,base,high)]
        balance.append(' & '.join([label]+values)+r'\\')
    out['balancerows'] = '\n'.join(balance)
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
                              '-output-directory=work','-halt-on-error','bands.tex'],
                             stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        message = run.stdout.decode('utf-8','replace')
        if run.returncode:
            raise SystemExit(message[-1500:])
    for line in message.splitlines():
        if any(k in line for k in ('Warning','Overfull','Missing character','Output written')):
            print(line)
    (here/'bands.pdf').write_bytes((work/'bands.pdf').read_bytes())
