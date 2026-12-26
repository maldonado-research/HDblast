"""Check the plotted curves, both tables, and all five pages after build.py."""
from csv import DictReader
from math import acos, degrees
from pathlib import Path
import runpy

import pymupdf

here = Path(__file__).resolve().parent
model = runpy.run_path(str(here.parent/'transport.py'))
solve, beam = model['solve'], model['Beam']
build = runpy.run_path(str(here/'build.py'))


def plot_checks():
    coarse, fine = build['curves'](), build['curves'](1536)
    assert (here/'work'/'curves.tex').read_text() == build['coordinates'](coarse)
    assert list(map(len,coarse.values())) == [41,241,261,261]
    for name in coarse:
        pairs = list(zip(coarse[name],fine[name],strict=True))
        assert all(abs(x-u)<1e-10 for (x,y),(u,v) in pairs)
        diff = max(abs(y-v) for (x,y),(u,v) in pairs)
        print(f'{name}  max change {diff:.4g} percentage points')
        assert diff < .0001
    for name in ('targetwave','highwave'):
        points = coarse[name]
        assert min(y for x,y in points if x<3.2)<-5
        assert max(y for x,y in points if 3.68<x<4.66)>8


def tables():
    with (here.parent/'cases.csv').open() as f:
        rows = list(DictReader(f))
    assert len(rows) == 15
    n = 1024
    ref = solve(beam('power',0.),n=n)[1][-1]
    assert f'{1e7*ref.integral:.5f}' == '8.39789'
    for row in rows:
        obj = beam(row['mode'],float(row['peak_deficit']))
        t,(a,b) = solve(obj,n=n)
        c = solve(obj,n=n,own=True)[1][-1]
        observed = (t,a.s,b.s,b.integral/ref.integral,c.integral/ref.integral,
                    b.rho/ref.rho,b.Y/ref.Y,b.heat,b.work,a.mu,b.mu)
        saved = list(map(float,list(row.values())[2:]))
        assert max(abs(v-w) for v,w in zip(observed,saved,strict=True)) < 1.e-7
    for d,expected in ((build['dt'],('0.27879','4.28','5.6824','0.0276')),
                       (.01,('1.00000','8.11','24.0092','0.0992'))):
        delay,(a,b) = solve(beam('pulse',d),n=n)
        gain = b.integral/ref.integral
        data = (f'{100*d:.5f}',f'{degrees(acos(1-d)):.2f}',
                f'{100*(gain-1):.4f}',f'{100*(b.rho/ref.rho-1):.4f}')
        assert delay == 0 and data == expected
        if d == build['dt']:
            assert abs(gain-model['target']) < 1e-9
            assert (f'{b.heat:.5f}',f'{b.work:.5f}') == ('0.00558','0.03712')
    controls = {'force':('3.4210','0.04473','-5.97'),
                'power':('4.9133','0.06855','-11.58'),
                'pulse':('0.2788','0.00000','5.68')}
    for mode,expected in controls.items():
        row, = [r for r in rows if r['mode']==mode and
                abs(float(r['mean_ratio'])-model['target'])<1e-9]
        d,t,own = map(float,(row['peak_deficit'],row['delay'],row['own_ratio']))
        assert (f'{100*d:.4f}',f'{t:.5f}',f'{100*(own-1):.2f}') == expected
    print('15 cases, 2 pulse amplitudes and 3 clock comparisons passed')


def pages():
    repo = 'https://github.com/maldonado-research/HDblast/'
    study = 'main/research/HDBLAST_OBLIQUE_TRANSPORT_20261226'
    web = 'https://maldonado-research.github.io/HDblast/arrival/#oblique'
    expected = {repo+'blob/'+study+'/'+f for f in
                ('transport.py','geometry.py','geometry.md','cases.csv')}
    expected.update([web, repo+'tree/'+study, 'https://doi.org/10.5281/zenodo.25432694',
                     'https://creativecommons.org/licenses/by/4.0/'])
    with pymupdf.open(here/'oblique.pdf') as pdf:
        assert len(pdf) == len(pdf.get_toc()) == 5
        assert pdf.metadata['author'] == 'Ricardo Maldonado'
        assert pdf.metadata['title'] == 'Can a change of direction brighten a pulse?'
        links = set()
        for page in pdf:
            assert '26 December 2026' in page.get_text()
            for word in page.get_text('words'):
                assert 45 < word[0] < word[2] < 549 and 22 < word[1] < word[3] < 817
            uris = {link['uri'] for link in page.get_links()}
            assert {web,repo+'tree/'+study} <= uris
            links.update(uris)
        assert links == expected
        for index,terms in [(3,['5.6824','24.0092','0.0276','0.0992','0.00558','0.03712']),
                            (4,['5.97','11.58','0.00278787984464'])]:
            assert all(term in pdf[index].get_text() for term in terms)
    print('5 pages, bookmarks, metadata, data labels, margins and link targets passed')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    pages()
    tables()
    plot_checks()
