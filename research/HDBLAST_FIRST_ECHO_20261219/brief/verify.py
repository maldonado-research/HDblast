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
import clock
import curvature
import echo
import figures
import inverse
import noise

pdf = Path('echo.pdf')
with pymupdf.open(pdf) as doc:
    assert len(doc) == len(doc.get_toc()) == 5
    assert doc.metadata['title'] == 'When the tide returns'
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
    print('Five pages and bookmarks, checked margins and decoded streams,',
          len(links), 'public links')

events = clock.solve(1/2048)
assert abs(events['first']-echo.RET) < 1e-9
assert abs(events['cutoff']-echo.END) < 1e-9
assert events['last'] < events['first'] < events['cutoff'] < events['second']
for k, v in dict(limit_d=.09858, limit_age=.32153, limit_radius=2.92471,
                 early_age=.15777, early_radius=2.68789,
                 age65=3.67142, radius65=15.45262).items():
    assert abs(events[k]-v) < 5e-6, k
assert round(100*events['limit_fraction'], 1) == 11.4
assert round(100*events['Y_first'], 1) == 66.5
chi = (np.arange(256)+.5)*np.pi/256
assert abs(np.mean((4*np.cos(chi)**2-1)*np.sin(chi)**2)) < 1e-13
sig = echo.bg(echo.RET)[0]
assert abs((echo.g-24*sig)/(2*(echo.g-16*sig)) - .0498) < 5e-5

delta, ref = figures.plot_data()
assert abs(delta['Wgap'](.65)/ref['Wgap'](.65) - .239818) < 1e-6
assert abs(delta['power'](.65)/ref['power'](.65) - 1.23528e-8) < 1e-13
assert abs(delta['patch'](echo.END)/delta['power'](echo.END) - .37) < .005
for gamma, expected in [(None, 3.759e-8), (0., 3.897e-8), (3., 3.880e-8)]:
    x, y, _ = echo.solve(31, 2, gamma=gamma)
    assert abs(x['power'][-1]-expected) < 5e-12
    u, b, q, *_ = curvature.solve(31, 2, gamma=gamma)
    at = curvature.project(u, x['u'])
    for key, independent, scale in [('Wgap', 'Wgap', 1), ('Wcore', 'Wcore', 1),
                                    ('power', 'proper', 1), ('patch', 'angular', echo.e**3)]:
        change = at @ (q[independent]/scale)
        prior = at @ (b[independent]/scale)
        limit = 1e-12 if key.startswith('W') else 1e-18
        assert max(abs(change-x[key])) < limit
        assert max(abs(prior-y[key])) < 1e-10
        if gamma is None:
            assert max(abs(delta[key](x['u'])-change)) < limit
            assert max(abs(ref[key](x['u'])-prior)) < 1e-10
    print('Gamma', gamma, 'metric and curvature solutions agree')

inverse.check()
actual = echo.solve(29)[0]
post = echo.meshes(29, echo.END)[1]
fake = echo.surface(post, 2, 1., np.zeros(29), target=actual['power'])[0]
assert abs(actual['electric'][-1]+.001022) < 5e-7
assert abs(fake['electric'][-1]+1.156e-10) < 5e-14
_, gain, amount, _ = noise.sensitivity(37)
assert abs(.1*amount/gain-.00110) < 5e-6
print('Verified', pdf, sha256(pdf.read_bytes()).hexdigest())
