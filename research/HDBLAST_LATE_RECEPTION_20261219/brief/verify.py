"""Run python3 -IB brief/verify.py after building the brief."""
from hashlib import sha256
import os
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
here = Path(__file__).resolve().parent
os.chdir(here)
os.environ['OPENBLAS_NUM_THREADS'] = '1'
sys.path[:0] = [str(here), str(here.parent)]
import numpy as np
import pymupdf
import curvature
import figures
import csv
import radial
import bounds
import receive

pdf = Path('reception.pdf')
with pymupdf.open(pdf) as doc:
    assert len(doc) == len(doc.get_toc()) == 6
    assert doc.metadata['title'] == 'What reaches the expanding wall?'
    assert doc.embfile_count() == 0
    links = {link['uri'] for p in doc for link in p.get_links()}
    for url in links:
        assert url.startswith(('https://github.com/maldonado-research/HDblast/',
                               'https://maldonado-research.github.io/HDblast/arrival/#',
                               'https://creativecommons.org/licenses/by/4.0/'))
        if '/blob/main/' in url:
            assert (here.parent / url.split('/')[-1]).is_file()
    assert all(56 < w[0] and w[2] < 540 and 22 < w[1] and w[3] < 818
               for p in doc for w in p.get_text('words'))
    tokens = [str(here), str(here.parent), str(Path.home()), 'file://',
              'workspace/', 'api_key', 'secret', '/tmp/']
    chunks = [pdf.read_bytes(), str(doc.metadata).encode(),
              *(p.get_text().encode() for p in doc),
              *(doc.xref_stream(i) for i in range(1, doc.xref_length())
                if doc.xref_is_stream(i))]
    assert not any(k.encode() in buf for k in tokens if len(k) > 1 for buf in chunks)
    print('Six pages and bookmarks, checked margins and decoded streams,',
          len(links), 'public links')

early, full, diff = figures.histories()
flip = figures.root(early['fraction'], .10, .30)
assert abs(flip-.229113134) < 1e-8 and flip < receive.RET
assert early['source'](flip) > 0
for key, value in dict(source=.86241, sample=.37830, beam=-.09480,
                       redshift=-1.86253, fraction=-.71662, tau=3.67142,
                       r=15.45262).items():
    assert abs(full[key](.65)-value) < 5e-6
assert abs(diff['source'](.65)-1.06532e-8) < 5e-14
assert abs(diff['fraction'](.65)-9.62885e-9) < 5e-15
assert round(100*diff['fraction'](.65)/diff['source'](.65),1)==90.4
assert abs(diff['flux'](.70)-9.76e-15) < 5e-18
assert abs(diff['fraction'](.70)-4.08e-8) < 5e-11
peak = figures.root(diff['flux'].deriv(), .61,.70)
store = figures.root(diff['dgeo'].deriv(), .61,.70)
late = figures.root(diff['E4'],.72,.75)
assert abs(diff['flux'](peak)-2.3015e-14) < 5e-19
assert abs(diff['dgeo'](store)-9.1129e-15) < 5e-20
assert abs(full['tau'](peak)-3.58373) < 5e-6
assert abs(full['tau'](store)-4.01335) < 5e-6
assert abs(full['tau'](late)-5.474) < .0005
assert abs(full['E4'](late)-9.92e-4) < 5e-7
assert min(diff[k](late) for k in ('flux','dgeo'))>0
assert max(diff[k](late) for k in ('Wplus','Wminus'))<0
print('Full contrast, early zero, flux and density peaks, late tidal sign checked')

with (here.parent / 'events.csv').open() as stream:
    rows = {row['gamma']: row for row in csv.DictReader(stream)
            if int(row['ell'])==2 and float(row['rate'])==1}
n = 23
for gas, stated in [(None, (.64371, .67209, .73351)),
                    (0., (.64397, .67231, .73364)),
                    (3., (.64393, .67228, .73362))]:
    row = rows['fluid' if gas is None else str(gas)]
    a, d, _ = curvature.solve(n, gamma=gas, end=.75)
    events = (curvature.event(d,n,'flux',5,True)[0],
              curvature.event(d,n,'dgeo',6,True)[0],
              curvature.event(d,n,'Weyl',8)[0])
    for i, key in enumerate(('flux_peak_u','density_peak_u','weyl_zero_u')):
        assert abs(stated[i]-events[i]) < 5e-6
        assert abs(float(row[key])-events[i]) < 1e-7
    print('Curvature events for damping', gas, events)
    if gas is None:
        assert abs(curvature.event(a,n,'fraction',2)[0]-flip) < 1e-9
        assert max(abs(events-np.array([peak, store, late]))) < 1e-7
        t = d['t']
        for segment, points in [(early,t<=receive.RET), (full,t>=receive.RET)]:
            for key in ('source','sample','beam','redshift','fraction'):
                assert max(abs(segment[key](t[points])-a[key][points])) < 1e-9
        late_t = t>=receive.RET
        mixed = diff['E4']-(diff['Wplus']+diff['Wminus'])/8
        assert max(abs(mixed(t[late_t])-.75*d['y'][late_t])) < 2e-17
        for key, limit in [('flux',1e-21),('dgeo',1e-19)]:
            assert max(abs(diff[key](t[late_t])-d[key][late_t])) < limit

other = curvature.solve(n, ell=4, end=.75)[0]
assert abs(curvature.event(other,n,'fraction',5)[0]-.63183019) < 1e-8
assert abs(other['fraction'][6*n-1]-.05241)<5e-6
radial.inequalities()
lo, hi = radial.run(2048), radial.run(4096)
assert all(abs(hi[k]-v)<1e-9*max(abs(v),1e-3) for k,v in lo.items())
assert abs(hi[.65,'fraction flux']-.016464)<5e-7
assert abs(hi[.65,'fraction density']+.036308)<5e-7
bounds.proof_constants()
low, high = bounds.run(1024), bounds.run(2048)
for k,v in high.items():
    assert max(abs(x-y) for x,y in zip(v[:4],low[k][:4])) < 2e-11
assert abs(high[.65][0]-1.06312)<5e-6 and abs(high[.65][1]-.78408)<5e-6
assert abs(high[bounds.end][0]-1.206125)<5e-7
print('Checked degree four, equal-age changes, spherical flux limit')
print('Verified', pdf, sha256(pdf.read_bytes()).hexdigest())
