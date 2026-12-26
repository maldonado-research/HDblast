"""Check a smooth power ramp on the retarded mesh. See ramp_check.md."""
from math import isfinite
from pathlib import Path
from subprocess import check_output,run
from tempfile import TemporaryDirectory


def solve(exe,n,angles,steps,d):
    output=check_output([str(exe),*map(str,(n,angles,steps,d,5)),'ramp'],text=True)
    raw=list(map(float,output.split()))
    assert len(raw)==24 and all(map(isfinite,raw))
    dm,da,dh,drift=raw[20:]
    assert dm<3e-5 and da<1e-8 and dh<1e-6 and drift<5e-7
    if n==1800:
        assert dm<6e-6 and da<1e-9 and dh<1.5e-7
    print(output.strip(),flush=True)
    return raw[10],*raw[15:19]


def verify(exe):
    target=1.0568242627433
    tables=[]
    for mesh in [(900,4,240),(1800,8,480)]:
        table=[solve(exe,*mesh,d) for d in (0,.0036,.004,.005)]
        base=table[0]
        assert 8.6898e-7<base[1]<8.6900e-7
        assert table[1][1]/base[1]+.005<target<table[2][1]/base[1]-.0004
        assert table[3][1]/base[1]>1.0727
        for trial in table[1:]:
            e,m,r,h,w=(a/b for a,b in zip(trial,base,strict=True))
            print('Earlier, later, density, heat and work ratios',e,m,r,h,w)
            assert e<1 and m>1 and r>1 and w<h<1
        tables.append(table)
    change=max(abs(a/b-1) for t,u in zip(*tables,strict=True)
               for a,b in zip(t,u,strict=True))
    print('Maximum fractional change in the five reported observables',change)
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
