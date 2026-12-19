"""Check plotted values against the independent curvature solution and PDF structure."""
import sys, csv
from pathlib import Path
from hashlib import sha256
import numpy as np
import pymupdf
from numpy.polynomial import Chebyshev
sys.path.insert(0,'..')
import wall, gas, weyl
f=Path("receiver.pdf")
with pymupdf.open(f) as d:
    assert len(d)==6 and len(d.get_toc())==6
    assert d.metadata['title']=='Does a reversal in the source tide reach the wall?'
    links={v['uri'] for p in d for v in p.get_links()}
    for x in links:
        assert x.startswith(("https://github.com/maldonado-research/HDblast/","https://maldonado-research.github.io/HDblast/arrival/#","https://creativecommons.org/licenses/by/4.0/","https://doi.org/10.5281/zenodo.25402287"))
    assert not any(k in p.get_text() for p in d for k in ['workspace','secret','api_key','<private>'])
    assert all(56 < x[0] and x[2] < 540 and 22 < x[1] and x[3]<818 for p in d for x in p.get_text('words'))
    print("6 pages, 6 bookmarks. Links:",*sorted(links))
def roots(p):
    r=[t.real for t in p.roots() if abs(t.imag)<1.e-8 and .002<t.real<wall.T6]
    for x in r:
        assert p(x-1e-5)*p(x+1e-5)<0
    return r
def fit(t,v):
    return Chebyshev.fit(t,v,len(t)-1)
rows=[r for r in Path('comparison.tex').read_text().splitlines() if '&' in r]
assert len(rows)==6
for i,line in enumerate(rows):
    ell,rate=(2,4)[i//3],(.25,1,4)[i%3]
    for n in [25,35,37]:
        m=wall.solve(n,ell,rate)
        r={k:fit(m['u'],v)for k,v in m.items()}
        ws=roots(r['Wgap'])
        we=roots(r['E4'])
        assert not roots(r['Wplus'])
        assert len(we)==1 and len(ws)<=1
        assert (len(ws)==0) == (ell==4 and rate<4)
        assert abs(r['geodesic'](0)) <1e-8
        if (ell,rate)==(2,1):
            assert not roots(r['geodesic'])
            assert not roots(r['dgeo'])
            assert abs(m['geodesic'][-1]+.00079526283)<1e-9
            assert abs(m['R3geo'][-1]+.00059134768)<1e-9
        if (ell,rate)==(2,4):
            w=roots(r['dgeo'])[0]
            assert f"{r['tau'](w):.4f}"=="1.6814"
            assert f"{r['r'](w):.3f}"=="5.671"
        if (ell,rate)==(4,1):assert abs(m['R3geo'][-1]-.00030593536)<1e-9
        reference=[str(ell),str(rate),
             f'{ws[0]:.5f}' if ws else '---',
             f"{r['r'](ws[0]):.4f}" if ws else '---',f"{we[0]:.5f}",
             f"{r['r'](we[0]):.4f}",f"{m['dgeo'][-1]*1e6:+.2f}"]
        assert reference==line.replace('$','').replace(chr(92),'').split(' & '),(reference,line)
print('Table, including crossings and endpoint density perturbation, checked at 25/35/37 nodes.')
def z(t,x):
    a=roots(fit(t,x))
    assert len(a)==1
    return a[0]
err=0
for gamma in np.linspace(0,10,41):
    m=wall.solve(37,2,1,gamma=gamma)
    u=z(m['u'],m['E4'])
    c,res=gas.solve(57,1,gamma)
    uq=z(c['t'],c['Weyl'])
    err=max(err,abs(u-uq))
    assert res<3e-8
assert err<3e-9
print('Gas curve maximum difference from 57-node curvature calculations',err)
for gamma,expect in [(None,'-60.45'),(0,'+45.13'),(3,'-11.61')]:
    m=wall.solve(37,2,3.6,gamma=gamma)
    c,res=weyl.solve(57,2,3.6) if gamma is None else gas.solve(57,3.6,gamma)
    A=(c['w']+c['z']+2*c['y'])/4+(3*c['R']-wall.B)*c.get('Pi',0.)
    assert f"{A[-1]*1e6:+.2f}"==f"{m['geodesic'][-1]*1e6:+.2f}"==expect
    assert c['Weyl'][-1]>0 and m['E4'][-1]>0
print("Data check passed",sha256(f.read_bytes()).hexdigest(),len(f.read_bytes()))
