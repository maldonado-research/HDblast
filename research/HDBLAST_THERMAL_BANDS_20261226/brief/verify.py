"""After building, audit the figures, numbers, links and PDF. No solver invocation."""
import csv
import math
from pathlib import Path
import re
import runpy
import pymupdf

if not __debug__:
    raise RuntimeError('Enable assertions')

here = Path(__file__).resolve().parent
source = runpy.run_path(str(here/'build.py'))
tex = (here/'work'/'curves.tex').read_text()
assert tex == source['data']()

# Check the plotted values by inverting the angular flux measure.
plots = {name: [(float(x),float(y)) for x,y in re.findall(r'\(([\d.]+),([\d.]+)\)',line)]
         for name,line in zip(('inner','outer','ribbon'),tex.splitlines()[:3],strict=True)}
assert len(plots['inner']) == len(plots['outer']) == 241
assert plots['ribbon'] == plots['inner']+plots['outer'][::-1]
e = 9/5
A = math.hypot(1,e)
g = 3*A/e-e/A
initial = 4/e**3/(A+math.sqrt(A*A-8/e**2))
for j,((s,i),(t,o)) in enumerate(zip(plots['inner'],plots['outer'],strict=True)):
    assert t == s == (490+j)/1000
    z = math.exp(-g*s)
    sigma = initial*z/(1-8*initial/g*(1-z))
    w = 1.01*sigma*(g-8*sigma)*(.10278215/sigma)**2.5/800
    h = math.cos(math.pi*min(0.5,max(0.,(.6-s)/.16,(s-.635)/.124)))**4
    assert 0 <= i < o < 6
    assert abs(1-math.cos(math.radians(i))-.0036*h) < 1e-11
    assert abs(math.sin(math.radians(o))**3-math.sin(math.radians(i))**3-w) < 6e-12
assert round(plots['inner'][130][1],2)==4.86
assert round(plots['outer'][130][1],2)==5.63
assert round(plots['outer'][207][1],2)==4.36

with (here.parent/'cases.csv').open() as file:
    rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(file)]
table = {(r['scale'],r['delta']):r for r in rows}
assert len(table) == len(rows) == 10
for row in rows:
    assert 0 < row['slow'] <= row['fast'] <= .8
    assert abs(row['heat']-row['work']-row['energy'])<1e-12
    assert abs(row['energy']*row['z']**3-row['density'])<1e-16
radial,base,high = table[0,0],table[5,0],table[5,.0036]
assert round(radial['early']/radial['late'],1)==13.5
assert high['heat'] < base['heat'] < radial['heat']
assert base['density'] < high['density'] < radial['density']

def gain(d,ref=radial,k='late'):
    return (table[5,d][k]-ref[k])*100/ref[k]

for ref in (base,radial):
    assert gain(.0035,ref) < 5.6824 < gain(.0036,ref)
    assert gain(.0036,ref,'early') < gain(.0035,ref,'early') < 0

repo='https://github.com/maldonado-research/HDblast/'
study='main/research/HDBLAST_THERMAL_BANDS_20261226'
urls = {repo+'blob/'+study+'/'+file for file in
        ('ports.md','ports.py','flow.md','flow.py','method.md','cases.csv','gradual.csv','launch.md','ramp_check.md')}
urls.update({repo+'tree/'+study,'https://maldonado-research.github.io/HDblast/arrival/#bands',
             'https://doi.org/10.5281/zenodo.25650181','https://creativecommons.org/licenses/by/4.0/'})
with pymupdf.open(here/'bands.pdf') as doc:
    assert len(doc)==len(doc.get_toc())==5
    assert doc.metadata['title']=='Can thermal radiation brighten a late pulse?'
    assert doc.metadata['author']=='Ricardo Maldonado'
    assert {l['uri'] for page in doc for l in page.get_links()}==urls
    for page in doc:
        for x,y,x1,y1,*_ in page.get_text('blocks'):
            assert 45<x<x1<550 and 22<y<y1<817
    title,cone,_,wall,thermal=[page.get_text().replace('−','-') for page in doc]
    for d in (0,.00278787984464,.0035,.0036,.005):
        assert f'{d*100:.3f}%\n{gain(d):+.3f}%' in title
        if 0<d<.005:
            assert f'{d*100:.3f}%\n{gain(d,k="early"):+.2f}%\n{gain(d):+.2f}%' in wall
    for value in (gain(.0035,base),gain(.0036,base),gain(.00359)):
        assert f'{value:.3f}%' in title
    for ref in (base,radial):
        assert f'{abs(gain(.0036,ref,"density")):.3f}%' in wall
    for key in ('heat','work','energy'):
        assert '\n'.join(f'{r[key]:.6f}' for r in (radial,base,high)) in wall
    assert all(x in cone for x in ('4.86','5.63','4.36'))
    assert all(x in thermal for x in ('1.043','1.43906','1.85734','0.08564'))
    with (here.parent/'gradual.csv').open() as file:
        ramp = {float(r['delta']):{k:float(v) for k,v in r.items()} for r in csv.DictReader(file)}
    def gradual(d,k='late'):
        return (ramp[d][k]-ramp[0][k])*100/ramp[0][k]
    assert gradual(.0036)<5.6824<gradual(.004) and gradual(.004,'early')<0
    for value in (gradual(.0036),gradual(.004),-gradual(.004,'early')):
        assert f'{value:.3f}%' in thermal
print('Verified 241 angle pairs, 10 balances, sharp and gradual comparisons, figures, table, pages and links.')
