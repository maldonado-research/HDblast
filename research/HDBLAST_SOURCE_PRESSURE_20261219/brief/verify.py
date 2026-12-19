"""Run python3 -IB brief/verify.py after building the brief."""
import csv
from hashlib import sha256
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Run with assertions enabled')
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import pymupdf
import figures as f

pdf = here / 'pressure.pdf'
with pymupdf.open(pdf) as doc:
    assert len(doc) == len(doc.get_toc()) == 5
    assert doc.metadata['title'] == 'Can the emitter turn down its light?'
    assert doc.embfile_count() == 0
    links = {link['uri'] for p in doc for link in p.get_links()}
    assert 'https://maldonado-research.github.io/HDblast/arrival/#pressure' in links
    for url in links:
        assert url.startswith(('https://github.com/maldonado-research/HDblast/',
                               'https://maldonado-research.github.io/HDblast/arrival/#',
                               'https://creativecommons.org/licenses/by/4.0/'))
        if '/blob/main/research/HDBLAST_SOURCE_PRESSURE_' in url and (here.parent/'README.md').exists():
            assert (here.parent / url.split('/')[-1]).is_file(), url
    assert all(56 < w[0] and w[2] < 540 and 22 < w[1] and w[3] < 818
               for p in doc for w in p.get_text('words'))
    tokens = [str(here), str(here.parent), str(Path.home()), 'file://',
              'workspace'+'/', 'api'+'_key', 'secret', '/'+'tmp/']
    chunks = [pdf.read_bytes(), str(doc.metadata).encode(),
              *(p.get_text().encode() for p in doc),
              *(doc.xref_stream(i) for i in range(1, doc.xref_length())
                if doc.xref_is_stream(i))]
    assert not any(k.encode() in buf for k in tokens if len(k)>1 for buf in chunks)
    table = doc[3].get_text().splitlines()
    print('Checked five pages and bookmarks, margins, decoded streams and', len(links), 'public links')

with (here.parent / 'cases.csv').open() as fp:
    cases = {float(row['P']):row for row in csv.DictReader(fp)}

def checks(n):
    reference = f.history('full',n)
    base = f.events(reference)[0]
    assert abs(base.change-8.39788543331e-7) < 3e-17
    start = reference[0][1][-1]
    assert abs(start.age-.504909407025) < 1e-10
    assert abs(start.sigma-.10278215185) < 1e-10
    assert abs(start.sigma-start.floor-.06336159705) < 1e-10
    assert abs(start.slope+.17837454171) < 1e-10
    assert abs(f.g**2/32-.20443527254) < 1e-10
    old = f.history('old',n)
    peak = old[-2][1][-1]
    assert peak.slope == max(abs(x.slope) for _, arc in old for x in arc)
    assert abs(peak.slope-1.57437641625) < 1e-10
    assert abs(peak.ramp-1.74407634368) < 1e-10
    assert abs(peak.t-3.67716957) < 5e-9
    target = f.events(old)[0].change/base.change
    assert abs(target-1.056824262743) < 1e-10
    gap = .039578507695
    fixed = f.history('gap',n,gap=gap)
    assert abs(f.events(fixed)[0].change/base.change-target)<1e-9
    assert round(100*gap/start.sigma,1)==38.5
    rate = 1.22039335213
    match = f.history(rate,n,turn=3.08402965)
    assert abs(f.events(match)[0].change/base.change-target) < 1e-10
    assert round(100*(1-rate/peak.slope),2)==22.48
    results = []
    for rate in f.SWITCH:
        r = cases[rate]
        h = f.history(rate,n)
        final, opening = f.events(h)
        turn = next(points[0] for mode,points in h if mode=='up')
        full = h[-1][1][0]
        assert h[-1][0]=='full' and turn.t < opening.t < full.t
        for _,points in h[1:]:
            for a in points:
                assert a.floor-1e-12 <= a.pressure <= a.sigma+1e-12
                assert -1e-12 <= a.alpha <= 1+1e-12 and abs(a.slope) <= rate
        floor = next((points[0] for mode,points in h if mode=='off'),None)
        assert bool(floor)==bool(r['floor_age'])==(rate>=1.)
        if floor:
            assert abs(floor.t-float(r['floor_age']))<1e-9
            if rate==1:
                assert round(turn.age-floor.age,5)==.02120
        flux = final.change/base.change
        density = final.density/base.density
        for k,v in dict(turn=turn.t,turn_u=turn.age,turn_fraction=turn.alpha,
                        opening_fraction=opening.alpha,cap_age=full.t).items():
            assert abs(float(r[k])-v)<1e-7,(rate,k,v,r[k])
        assert abs(final.change-float(r['mean_flux']))<4e-17
        assert abs(flux-float(r['flux_ratio']))<1e-10
        assert abs(density-float(r['density_ratio']))<1e-8
        row = [f'{rate:.2f}',f'{turn.t:.5f}',f'{full.t:.5f}',f'{opening.alpha:.2%}',
               f'+{flux-1:.2%}',f'−{1-density:.2%}']
        assert any(table[j:j+len(row)]==row for j in range(len(table))),row
        results.extend([flux,density,full.t,turn.age,opening.alpha])
    return results

coarse,fine = checks(192),checks(384)
drift = max(abs(a-b) for a,b in zip(coarse,fine,strict=True))
assert drift<1e-9
print('Checked full power, rate cost, constant deficit, matched mean, five trials and printed table')
print('Maximum refinement change',drift)
print('Verified', pdf.name, sha256(pdf.read_bytes()).hexdigest())
