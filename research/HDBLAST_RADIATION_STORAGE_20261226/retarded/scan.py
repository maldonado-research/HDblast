"""Compare unit wall exposures over a range of start times."""
from concurrent.futures import ThreadPoolExecutor
from csv import reader
from math import fsum, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from sys import argv,path

path.insert(0,str(Path(__file__).resolve().parent))

from retarded import compile_grid, here, output, modes, coarse, fine, lifetimes, saved


def integrate(exe,key):
    r=output(exe,key)
    assert len(r)==6+226*5+4
    assert all(0<x<t for x,t in zip(r[-4:],(2.1e-5,6e-9,6e-7,1e-6),strict=True))
    bins=r[11:-4:5]
    assert len(bins)==225 and min(bins)>0
    return [fsum(bins[i:i+100]) for i in range(126)]


def scan(exe,mesh,t):
    with ThreadPoolExecutor(2) as pool:
        histories=list(pool.map(lambda k:integrate(exe,(*mesh,t,k)),modes))
    return [((i-100)/100,v[0],*(x/v[0]-1 for x in v[1:])) for i,v in enumerate(zip(*histories,strict=True))]


def table():
    data={}
    with (here/'scan.csv').open() as f:
        rows=reader(f)
        assert next(rows)=='times residence shift control A B short_A short_B'.split()
        for n,t,*v in rows:
            data.setdefault((int(n),float(t)),[]).append(tuple(map(float,v)))
    assert len(data)==4
    return data


def validate(data):
    fixed=saved()
    for mesh in (coarse,fine):
        for t in lifetimes:
            rows=data[mesh[0],t]
            assert len(rows)==126
            for i,r in enumerate(rows):
                assert len(r)==6 and r[0]==(i-100)/100
                assert all(map(isfinite,r)) and r[1]>0
                assert (r[2]>0)==(i>=50) and r[3]<0
                assert (r[4]>0)==(i>100) and (r[5]>0)==(i>=100)
            assert min(abs(x) for r in rows for x in r[2:])>5e-5
            for j in (2,4):
                starts=[r[0] for r in rows if r[j]*r[j+1]<0]
                assert starts==([0.] if j==4 else [i/100 for i in range(-50,26)])
            # Check the overlapping integrals against the two fixed exposures.
            errors=[]
            for i,index in [(0,0),(100,1)]:
                row=rows[i]
                for mode in modes:
                    flux=row[1]*(1+row[mode]) if mode else row[1]
                    errors.append(abs(flux/fixed[(*mesh,t,mode)][index]-1))
            print('Mesh, lifetime, largest fractional change at original windows',
                  mesh,t,max(errors),flush=True)
            assert max(errors)<2e-6
    gap=max(abs(x-y) for t in lifetimes
            for r,s in zip(data[coarse[0],t],data[fine[0],t],strict=True)
            for x,y in zip(r[2:],s[2:],strict=True))
    print('Maximum contrast change across meshes',gap,flush=True)
    assert gap<2e-5


def main():
    if not __debug__ or argv[1:] not in ([],['--full'],['--tables']):
        raise SystemExit('Use python3 -IB scan.py [--full | --tables]')
    data=table()
    validate(data)
    if '--tables' in argv:
        return
    with TemporaryDirectory() as temp:
        exe=compile_grid(Path(temp),scan=True)
        for mesh in ((coarse,fine) if '--full' in argv else (coarse,)):
            for t in lifetimes:
                rows=scan(exe,mesh,t)
                for r,s in zip(rows,data[mesh[0],t],strict=True):
                    assert r[0]==s[0] and abs(r[1]/s[1]-1)<1e-9
                    assert max(abs(x-y) for x,y in zip(r[2:],s[2:],strict=True))<1e-9
                data[mesh[0],t]=rows
    validate(data)
    print('All sampled signs reproduced for the selected meshes.')


if __name__=='__main__':
    main()
