"""Finite angular spectrum test. Rational source margins and shifted transport."""
from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory


def source_bounds():
    p=run_path(str(Path(__file__).with_name('ports.py')))
    p['verify']()
    e,al,bl,gl,gh,ref=(p[k] for k in ('e','al','bl','gl','gh','sigma_ref'))
    floor=Q(1,10**8)
    d=Q('.0071')
    assert (Q('.001')+Q('.00065')+floor)**2<(d*(2-d))**3
    assert p['source'](Q('.75'),800)[0]>Q('.064')
    # U >= .064*(1-.24), D=e*X_ref*sqrt(U/ref)
    assert (e*10**6)**2*Q('.064')*Q('.76')>10**12*ref
    assert (10**6)**3*floor>2000**3
    assert Q('1.01')**2*(1-Q('.0027'))**5*(Q('.998'))**2>1
    assert 4350*(1+Q(1,10**5))<4484
    # Upper bound from the cumulative mode count.
    k=Q(1,10**6)
    assert (6*k*12+12*k*k*4+8*k**3*2)/24<Q(1,10**5)
    print('Angular floor, scaled temperature, finite power and occupancy checks passed.')


def shifts():
    api=run_path(str(Path(__file__).with_name('verify.py')))
    with TemporaryDirectory() as f:
        exe=api['build'](f,'bands')
        for mesh in [(500,8,48),(1000,12,96)]:
            ref,trial=(api['solve'](exe,5,d,.1,mesh,offset=1e-8) for d in (0.,.004))
            m=trial['late']/ref['late']
            print('Shifted late means and ratio',mesh,ref['late'],trial['late'],m)
            assert 1.05728<m<1.05731
            assert trial['early']<ref['early'] and trial['heat']<ref['heat']


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    source_bounds()
    shifts()
