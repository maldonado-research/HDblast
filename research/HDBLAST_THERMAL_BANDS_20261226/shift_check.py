"""Translate both smooth-launch bands in q by +1e-8 at fixed width.

The continuum ray calculation checks the gain after translation. It does
not model discrete spherical modes or certify the small change in gain.
"""
from math import isfinite
from pathlib import Path
from subprocess import check_output,run
from tempfile import TemporaryDirectory


def trial(exe,mesh,delta,shift=True):
    args=[str(exe),*map(str,mesh),str(delta),'5','ramp']
    if shift:
        args.append('shift')
    raw=list(map(float,check_output(args,text=True).split()))
    assert len(raw)==24 and all(map(isfinite,raw))
    dm,da,dh,drift=raw[20:]
    assert dm<3e-5 and da<1e-8 and dh<1e-6 and drift<5e-7
    if mesh[0]==1800:
        assert dm<6e-6 and da<1e-9 and dh<1.5e-7
    return raw[10],*raw[15:19]


def verify(exe):
    tables=[]
    for grid in ((900,4,240),(1800,8,480)):
        control=trial(exe,grid,0.)
        pulse=trial(exe,grid,.004)
        print('Grid, shifted unsteered and steered observables',grid,control,pulse)
        ratios=[a/b for a,b in zip(pulse,control,strict=True)]
        print('Previous, late, density, heat and work ratios',*ratios)
        e,m,r,h,w=ratios
        assert e<1 and r>1 and w<h<1
        assert 1.0568242627433+.0004<m<1.0574
        if not tables:
            # A regression guard for a silently ignored shift switch.
            original=trial(exe,grid,.004,False)
            assert 1e-8<abs(original[1]/pulse[1]-1)<1e-5
        tables.append((control,pulse))
    change=max(abs(x/y-1) for a,b in zip(*tables,strict=True)
               for x,y in zip(a,b,strict=True))
    print('Maximum fractional change across the two resolutions',change)
    assert change<5e-6


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    source=Path(__file__).resolve().with_name('retarded.cpp')
    with TemporaryDirectory() as path:
        exe=Path(path)/'retarded'
        run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
             '-Wall','-Wextra','-Werror',str(source),'-o',str(exe)],check=True)
        verify(exe)
