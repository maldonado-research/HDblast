"""After building, run python3 -IB brief/verify.py with the study's cases.csv in place."""
import csv
from hashlib import sha256
from math import expm1, fsum, inf, log1p
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError('Enable assertions')
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import pymupdf
import figures as f

pdf = here / 'joint.pdf'
study = 'research/HDBLAST_JOINT_EMISSION_20261219'
prefix = 'https://github.com/maldonado-research/HDblast/'
filenames = ('independent.md', 'comparison.md', 'modes.md', 'aperture.md', 'cases.csv')
with pymupdf.open(pdf) as doc:
    assert len(doc) == len(doc.get_toc()) == 5
    assert doc.metadata['title'] == 'Which radiation can carry the pulse?'
    assert doc.metadata['author'] == 'Ricardo Maldonado'
    assert doc.embfile_count() == 0
    urls = {link['uri'] for page in doc for link in page.get_links()}
    assert urls == {'https://maldonado-research.github.io/HDblast/arrival/#joint',
                    'https://doi.org/10.5281/zenodo.25404906',
                    'https://creativecommons.org/licenses/by/4.0/',
                    prefix + 'tree/main/' + study,
                    *(prefix + 'blob/main/' + study + '/' + name for name in filenames)}
    if (here.parent/'README.md').exists():
        assert all((here.parent / name).is_file() for name in filenames)
    assert all(56 < w[0] and w[2] < 540 and 22 < w[1] and w[3] < 818
               for page in doc for w in page.get_text('words'))
    pages = [p.get_text() for p in doc]
    tokens = [str(here), str(here.parent), str(Path.home()), 'file://',
              'workspace'+'/', 'api'+'_key', 'secret', '/'+'tmp/']
    chunks = [pdf.read_bytes(), str(doc.metadata).encode(),
              *(p.encode() for p in pages),
              *(doc.xref_stream(i) for i in range(1, doc.xref_length())
                if doc.xref_is_stream(i))]
    assert not any(k.encode() in buf for k in tokens if len(k)>1 for buf in chunks)
print('Checked five pages and bookmarks, margins, decoded streams and', len(urls), 'link targets')


def entropy(mean):
    return log1p(mean)+mean*log1p(1/mean)


def quadrature(tau, cap=48., steps=16384):
    # Composite midpoint after x=cap*t^4 to smooth the logarithmic singularity.
    def integrand(t):
        return 4*cap*t**3*entropy(tau/expm1(cap*t**4))
    return fsum(integrand((i+.5)/steps) for i in range(steps))/(steps*f.PLANCK)


out, local = f.gray(.1)
assert abs(10*quadrature(.1)-out)<1e-10
assert abs(10*(quadrature(1)-quadrature(.9))-local)<1e-10
assert all(f'{v:.3f}' in pages[2].splitlines() for v in (out, out-local, local))
assert f'{out:.4f}' in pages[2] and f'{local:.5f}' in pages[2]
for share in (.001, .001309265221337, .1, .5):
    x, allowance = f.cutoff(share)
    direct = (4*x/16384)*fsum(t**3*(x*t**4)/expm1(x*t**4)
                               for t in ((i+.5)/16384 for i in range(16384)))
    assert abs(direct/(share*f.PLANCK)-1)<3e-9
    assert abs(quadrature(1,x)/share-allowance)<3e-8
c0 = 4.1379679041
m = 1/expm1(.048)
assert entropy(m)/(.048*m) < c0
print('Checked split outputs, spectral integrals and gap test')

with (here.parent/'cases.csv').open() as fp:
    rows = [{k:float(v) for k,v in row.items()} for row in csv.DictReader(fp)]
assert len(rows) == 35
assert {(r['P'],r['K']) for r in rows} == {(p, 2**i) for p in (1,1.5,2,4,10) for i in range(1,8)}
target = 1.0568242627433
# Constant-C entries give (P, C, pressure-to-entropy transition age, turn age).
fixed = [(1.5,6.70527696312,2.3448095933882,3.193350443447),
         (2,5.508038513577,f.FIRST,3.30550915738),
         (4,4.722545551652,f.FIRST,3.480218951496)]


def checks(n):
    reference = f.history(None,n)[-1][1][-1]
    assert abs(reference.flux-8.39788543331e-7) < 3e-17
    results = []
    errors = [0.,0.]

    def follow(P, **kw):
        arcs = f.history(P,n,**kw)
        high = arcs[-1][1][0]
        turn = next(pts[-1] for mode,pts in arcs if mode=='entropy')
        opening = high if P==inf else arcs[-2][1][0]
        assert opening.t == f.OPEN
        assert all(-1e-10 <= pt.alpha <= 1+1e-10 and pt.margin >= -1e-8
                   for _,pts in arcs for pt in pts)
        final = arcs[-1][1][-1]
        ratio, density = final.flux/reference.flux, final.density/reference.density
        results.extend((turn.alpha,opening.alpha,high.t,ratio,density))
        return turn, opening, high, ratio, density

    for P in f.TRIAL:
        turn,opening,high,ratio,density = follow(P)
        assert abs(ratio-target)<1e-10
        assert f'{f.TRIAL[P][0]:.2f}' in pages[0].splitlines()
        if P==2:
            for value in (f'{turn.alpha:.2%}', f'{turn.rho:.3%}', f'{turn.x:.6f}', f'{turn.C:.3f}'):
                assert value in pages[3],value
            for value in (f'{turn.t:.5f}',f'{turn.alpha:.2%}',f'{opening.alpha:.2%}',
                          f'{high.t:.5f}',f'{1-density:.2%}',f'{ratio-1:.2%}'):
                assert value in pages[4],value
    for P,C,s,r in fixed:
        turn,opening,_,ratio,_ = follow(P,const=C,K=1,transition=s,turn=r)
        assert abs(ratio-target)<1e-10
        line = f'{P:.2f}\n{C:.4f}\n{turn.alpha:.2%}\n{opening.alpha:.2%}'
        assert line in pages[1],line
    for P,C,r,v in [(2,2,3.474050143594,1.030356202336),
                    (inf,2,f.OPEN,1.03291588503486),(inf,c0,f.OPEN,target)]:
        ratio = follow(P,const=C,K=1,transition=f.FIRST,turn=r)[3]
        assert abs(ratio-v)<1e-10
    for row in rows:
        turn,opening,high,ratio,density = follow(row['P'],K=row['K'],
                                                transition=row['entropy_age'],turn=row['turn'])
        for key,value in dict(turn_fraction=turn.alpha,opening_fraction=opening.alpha,
                              cap_age=high.t).items():
            assert abs(row[key]-value)<1e-9,(row['P'],row['K'],key,value)
        assert abs(row['mean_flux']-reference.flux*ratio)<1e-16
        errors[0] = max(errors[0],abs(row['flux_ratio']-ratio))
        errors[1] = max(errors[1],abs(row['density_ratio']-density))
    assert max(errors) < 1e-10
    print(n, 'steps per unit age. Maximum differences from the 35 flux and density ratios', *errors)
    return results


coarse, fine = checks(192), checks(384)
drift = max(abs(a-b) for a,b in zip(coarse,fine,strict=True))
assert drift < 1e-9
print('Verified five spectral thresholds and constant-allowance table at supplied switches')
print('Maximum change with refinement',drift)
print('Verified',pdf.name,sha256(pdf.read_bytes()).hexdigest())
