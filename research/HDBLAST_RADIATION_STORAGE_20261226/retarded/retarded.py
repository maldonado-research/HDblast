"""Rebuild the retarded solver with two mixed storage lifetimes."""
from concurrent.futures import ThreadPoolExecutor
from csv import reader
from fractions import Fraction
from hashlib import sha256
from math import isfinite
from pathlib import Path
from subprocess import check_output, run
from sys import argv
from tempfile import TemporaryDirectory


here = Path(__file__).resolve().parent
source = here.parents[1]/'HDBLAST_CAUSAL_STEERING_20261226'/'grid.cpp'


def compile_grid(folder, original=source, scan=False):
    buf = original.read_bytes()
    assert sha256(buf).hexdigest()=='e09dd8e07024aff1d27136a63bfbcfd9da8dbdedf1c4e2575d47dc3ccffbf5fe'
    cpp = buf.decode()
    cpp = cpp[:cpp.index('    Stream sample(')] + (here/'sample.cpp').read_text() + cpp[cpp.index('    double mass('):]
    for before,after in [
        ('constexpr int cap=32;', 'constexpr int cap=112;'),
        ('struct Solver {',(here/'delay.cpp').read_text()+'\nstruct Solver {'),
        ('sample(p,beams[i].q,F)', 'sample(p,i,F)'),
        ('sample(b.ray[i],beams[i].q,F)', 'sample(b.ray[i],i,F)'),
        ('++active;', 'active+=histories;'),
        ('need(argc==7 || argc==8);', 'need(argc==11);'),
        ('if(argc==8){', 'if(argc==11){'),
        ('    s.run();', '    s.setup(std::stod(argv[8]),std::stoi(argv[9]),std::stoi(argv[10]));\n    s.run();'),
    ]:
        assert cpp.count(before)==1
        cpp = cpp.replace(before,after)
    if scan:
        goals = ','.join('first+('+str(j)+'/100.)' for j in range(-100,126))
        before = '{first-1,first,first+1}'
        assert cpp.count(before)==1
        cpp=cpp.replace(before,'{'+goals+'}')
    file=folder/'retarded.cpp'
    file.write_text(cpp)
    exe=folder/'retarded'
    run(['g++','-O3','-std=c++17','-ffp-contract=off','-fno-fast-math','-Wall','-Wextra','-Werror',file,'-o',exe],check=True)
    return exe

coarse=(900,8,240,3,5000)
fine=(1800,12,480,5,10000)
lifetimes=(.0001,.00016)
modes=(0,2,3,4,5)
longer=(.00028,.00032)
cases=[(t,k) for t in lifetimes for k in modes]
cases.extend((t,k) for t in longer for k in (0,5))
keys=[(*mesh,t,k) for mesh in (coarse,fine) for t,k in cases]
columns='times angles radial histories rate residence mode early late density heat work z mass_error speed_error heat_error max_shift'.split()


def output(exe,key):
    n,k,nx,m,p,t,mode=key
    command = [n,k,nx,.004 if mode else 0,.005 if mode in (2,3) else 0,.125,mode,t,m,p]
    r = list(map(float,check_output([exe,*map(str,command)],text=True).split()))
    assert all(map(isfinite,r)) and tuple(r[:6])==tuple(command[:6])
    return r


def observe(exe,key):
    r=output(exe,key)
    assert len(r)==25
    return (r[11],*r[16:])


def measures(v):
    early,late,r,heat,work,z,dm,da,dh,de = v
    assert 0<dm<2.1e-5 and 0<da<6e-9 and 0<dh<6e-7 and 0<de<1e-6
    assert 0<late<early and 0<work<heat
    assert abs((heat-work)*z**3/r-1)<1e-11
    return early,late,r,heat,work,z,r/z**3


def saved():
    with (here/'grid.csv').open() as stream:
        rows=reader(stream)
        assert next(rows)==columns
        data={}
        for r in rows:
            key=(*map(int,r[:5]),float(r[5]),int(r[6]))
            assert key not in data
            data[key]=tuple(map(float,r[7:]))
    assert list(data)==keys
    return data


def validate(data):
    t=Fraction("0.00016")
    g=Fraction("2.56")
    age=(t/(1-g*t)+2*t/(1-2*g*t))/2
    assert age<Fraction("0.000241")
    assert Fraction("0.000241")*Fraction("0.172")<Fraction("0.00004146")
    contrasts={}
    for key,v in data.items():
        control=measures(data[(*key[:-1],0)])
        x=tuple(a/b-1 for a,b in zip(measures(v),control,strict=True))
        contrasts[key]=x
        t,mode=key[-2:]
        if mode:
            assert x[0]<0 and x[3]<0 and x[4]<0
            if mode==2:
                assert .0055<x[1]<.0056
            elif mode==3:
                assert -.035<x[1]<-.034
            elif mode==4:
                assert -.0012<x[1]<-.0009
            elif t in lifetimes:
                assert .00019<x[1]<.0003
            elif t==.00028:
                assert .000016<x[1]<.000019
            else:
                assert -.000043<x[1]<-.000041
    diff=max(abs(u-v) for t,k in cases for u,v in zip(
        contrasts[(*coarse,t,k)],contrasts[(*fine,t,k)],strict=True))
    print('Largest absolute mesh change in contrast',diff,flush=True)
    assert diff<1.1e-6


def main():
    if not __debug__ or argv[1:] not in ([],['--full'],['--tables']):
        raise SystemExit('Use python3 -IB retarded.py [--full | --tables]')
    data=saved()
    validate(data)
    if '--tables' in argv:
        return
    subset=[k for k in keys if k[:5]==coarse or '--full' in argv]
    with TemporaryDirectory() as temp, ThreadPoolExecutor(2) as pool:
        exe=compile_grid(Path(temp))
        for key,v in zip(subset,pool.map(lambda k:observe(exe,k),subset),strict=True):
            assert max(abs(x/y-1) for x,y in zip(measures(v),measures(data[key]),strict=True))<1e-9
            data[key]=v
    validate(data)
    print('Verified saved rows and replayed cases',len(data),len(subset))


if __name__=='__main__':
    main()
