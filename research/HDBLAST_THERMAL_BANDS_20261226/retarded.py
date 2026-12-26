"""Eulerian transfer and conservation checks. See retarded.md."""
from pathlib import Path
from subprocess import run,check_output
from tempfile import TemporaryDirectory
from math import isfinite

folder=Path(__file__).resolve().parent


def solve(exe,n,angles,steps,delta,width):
    output=check_output([str(exe),*map(str,(n,angles,steps,delta,width))],text=True)
    values=list(map(float,output.split()))
    assert len(values)==24 and all(map(isfinite,values))
    early,late,rho,heat,work=values[10],*values[15:19]
    dm,da,dh,drift=values[20:]
    assert dm<4e-5 and da<1e-8 and dh<1e-6 and drift<5e-7
    assert 0<late<early and 0<work<heat
    if n==1800:
        assert dm<4e-6 and da<1e-9 and dh<1e-7
    print(output.strip(),flush=True)
    return early,late,rho,heat,work


def verify(exe):
    reference=8.397885433352895e-7
    target=1.0568242627433
    base=solve(exe,900,2,240,0,0)
    assert abs(base[1]/reference-1)<2e-7
    thin=solve(exe,900,8,240,.00278787984464,1)
    assert 1.04954<thin[1]/reference<1.04955
    results=[]
    for n,angles,steps in [(900,4,240),(1800,8,480)]:
        trials=[solve(exe,n,angles,steps,d,5) for d in (0,.0035,.0036)]
        control,left,right=trials
        for ref in (control[1],reference):
            ratios=[t[1]/ref for t in (left,right)]
            print('Late ratios',*ratios)
            assert ratios[0]+.00015<target<ratios[1]-.00015
        for trial in (left,right):
            assert trial[0]<control[0] and control[2]<trial[2]<base[2]
            assert trial[3]<control[3] and trial[4]<control[4]
        results.append(trials)
    change=max(abs(a/b-1) for t,u in zip(*results,strict=True)
               for a,b in zip(t,u,strict=True))
    print('Maximum fractional change in the five reported observables',change)
    assert change<2e-6


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    with TemporaryDirectory() as path:
        exe=Path(path)/'retarded'
        run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math',
             '-Wall','-Wextra','-Werror',str(folder/'retarded.cpp'),'-o',str(exe)],check=True)
        verify(exe)
