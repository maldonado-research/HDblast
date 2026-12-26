"""Check the rebuilt brief, control plots, two simulation grids, amounts and links."""
import cmath
import csv
import math
from pathlib import Path
import re
import runpy
import pymupdf

if not __debug__:
    raise RuntimeError('Enable assertions')

here = Path(__file__).resolve().parent
tex = (here/'work'/'curves.tex').read_text()
assert tex == runpy.run_path(str(here/'build.py'))['data']()


def points(name):
    row, = [x for x in tex.splitlines() if x.startswith(r'\def'+'\\'+name+'{')]
    return [(float(x), float(y)) for x,y in re.findall(r'\(([-\d.]+),([-\d.]+)\)',row)]


# Independently integrate the filtered pulse. Angles for the analytic build
# were generated from exact harmonic solutions on each segment.
def h(t):
    if t <= .52 or t >= .697:
        return 0.
    return math.sin(math.pi*min((t-.52)/.16,.5,(.697-t)/.124))**4


def history():
    value = 0.
    result = {}
    step = 1/40000
    for i in range(420*40+1):
        s = .5+i*step
        if i%40==0:
            result[i//40] = value
        def rhs(offset, y):
            return (h(s+offset)-y)*step/.005
        a = rhs(0,value)
        b = rhs(step/2,value+a/2)
        c = rhs(step/2,value+b/2)
        d = rhs(step,value+c)
        value += (a+2*b+2*c+d)/6
    return result


r = history()
for plot,taps in (('traceA',((0,1),(120,3))),('traceB',((60,3),(180,1)))):
    xy = points(plot)
    assert len(xy)==211
    for i,(x,y) in enumerate(xy):
        assert x==2*i
        assert abs(y-sum(w*r.get(x-t,0.) for t,w in taps)/4)<6e-10
    mean = sum(w*t for t,w in taps)/4000
    variance = sum(w*(t/1000-mean)**2 for t,w in taps)/4
    assert abs(mean+.005-.095)<1e-15 and abs(variance+.005**2-.002725)<1e-15

kernel = points('kernelplot')
assert len(kernel)==401
for i,(x,y) in enumerate(kernel):
    assert x==i/100
    z = cmath.exp(-1j*math.pi*x/2)
    for F in ((1+3*z*z)/4,(3*z+z**3)/4):
        assert abs(abs(F)**2-y)<6e-10

shape = points('shapeplot')
assert len(shape)==201 and shape[0]==(0,0) and shape[-1]==(1.25,0)
for i,(x,y) in enumerate(shape):
    v,w = shape[200-i]
    assert abs(x+v-1.25)<2e-9 and y==w
    if i in (0,200):
        continue
    t = math.tan(i*math.pi/400)**2
    left, right = t**3/(1+t**3), 1/(1+t**3)
    assert abs(x-left-(left**(1/3)+1-right**(1/3))/8)<6e-10
    assert abs(y-24/(24+left**(-2/3)+right**(-2/3)))<6e-10
assert max(y for _,y in shape)==shape[100][1] and round(shape[100][1],3)==.883


def rows(name):
    with (here.parent/name).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]


samples = rows('results.csv')
table = {(row['delay'],row['tau'],row['delta']):row for row in samples if row['beta']==.125}
base = table[0,0,0]
assert base==samples[0]
for row in samples:
    assert abs(row['heat']-row['work']-row['energy'])<3e-14
    assert abs(row['density']-row['energy']*row['z']**3)<1e-18
for code in (2,3):
    row = table[code,.005,.004]
    assert .683<row['slow']<row['fast']<.687


def change(code,tau,k='late',d=.004):
    return (table[code,tau,d][k]-base[k])*100/base[k]


for code,curve in enumerate(('decayplot','pureplot')):
    plot = points(curve)
    assert len(plot)==7 and plot[0]==(0,points('pureplot')[0][1])
    for x,y in plot:
        assert abs(y-change(code if x else 0,round(x/1000,6))) < 6e-10

other = {(r['delay'],r['tau'],r['delta']):r for r in rows('grid.csv')
         if r['times']==1800 and r['beta']==.125}
for code,t in ((2,.005),(3,.005),(4,0),(5,0)):
    ratio = other[code,t,.004]['late']/other[0,0,0]['late']-1
    assert ratio*change(code,t)>0 and abs(100*ratio-change(code,t))<.00003


def fmt(y):
    return f'{y:+.3f}%'


root = 'https://github.com/maldonado-research/HDblast/'
study = 'main/research/HDBLAST_CAUSAL_STEERING_20261226'
links = {root+'blob/'+study+'/'+name for name in
         ('README.md','source.md','phase.md','transport.md','actuator.md','grid.md','results.csv')}
links.update({root+'tree/'+study,'https://maldonado-research.github.io/HDblast/arrival/#steering',
              'https://doi.org/10.5281/zenodo.25655335','https://creativecommons.org/licenses/by/4.0/'})
with pymupdf.open(here/'steering.pdf') as doc:
    assert len(doc)==len(doc.get_toc())==5
    assert doc.metadata['title']=='Same steering spectrum, different late pulses'
    assert doc.metadata['author']=='Ricardo Maldonado'
    assert {l['uri'] for page in doc for l in page.get_links()}==links
    for page in doc:
        for x,y,x1,y1,*_ in page.get_text('blocks'):
            assert 45<x<x1<550 and 22<y<y1<817
    first, pair, sweep, source, ledger = [p.get_text().replace('−','-') for p in doc]
    for code in (2,3):
        assert fmt(change(code,.005)) in first
    assert f'{change(2,.005)-change(3,.005):.3f}' in first
    assert fmt(change(4,0)) in pair and fmt(change(5,0)) in pair
    assert '0.002725' in pair and '0.7681' in pair
    for t in (0,.005,.01,.02):
        assert '\n'.join([f'{t:.3f}']+[fmt(change(i,t,k)) for i in (2,3)
                                             for k in ('early','late')]) in sweep
    for v in (change(0,.04),change(1,.04),change(0,.005,d=.005),change(0,.005,'heat',.005)):
        assert fmt(v) in sweep
    assert all(v in source for v in ('0.632%', '0.883', '12%', '12.5%'))
    assert '0.00254' in ledger and '0.236' in ledger
    for k in ('late','heat','work','energy'):
        trial = [base, table[2,.005,.004],table[3,.005,.004]]
        values = [f'{x[k]*1e7:.5f}' if k=='late' else f'{x[k]:.7f}' for x in trial]
        assert '\n'.join(values+[fmt(change(i,.005,k)) for i in (2,3)]) in ledger
print('Checked both steering traces, frequency and angular plots, delays, energy tables,')
print('both grids on two pairs, five pages and all links.')
