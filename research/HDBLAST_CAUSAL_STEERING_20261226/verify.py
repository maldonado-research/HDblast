"""Reproduce the moving-wall comparisons. Python 3.12 and g++ with C++17."""
from concurrent.futures import ThreadPoolExecutor
from csv import DictReader
from math import isfinite
from pathlib import Path
from subprocess import check_output, run
from sys import argv
from tempfile import TemporaryDirectory

base = Path(__file__).resolve().parent
metrics = ('early','late','density','heat','work','energy','z')
standard = (1000,16,96,.8)
key_cases = [(0,0,.125,0),(.004,.04,.125,0),(.004,.04,.125,1),
             (.005,.005,.125,0),(.004,.005,.125,2),(.004,.005,.125,3),
             (.004,0,.125,4),(.004,0,.125,5)]


def read(name):
    with (base/name).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in DictReader(f)]


def key(r):
    return r['delta'],r['tau'],r['beta'],int(r['delay'])


def compare(data):
    def contrast(d,t,mode=0,column='late',beta=.125):
        return data[d,t,beta,mode][column]/data[0,0,beta,0][column]-1
    # Retain the thin-band control and earlier shifted calculation.
    assert abs(contrast(.004,0,beta=0)-.0572941173863)<1e-7
    assert contrast(.004,0)<.0568242627433<contrast(.005,.007)
    assert contrast(.005,.008)<.0568242627433 and contrast(.005,.005)>.0606
    assert contrast(.004,.04,1)<-.0039<0<.0082<contrast(.004,.04)
    assert contrast(.004,.0628)>1.3e-5 and contrast(.004,.06295)<-1.6e-5
    assert contrast(.004,.011749,0,'density') < -1.8e-7
    assert contrast(.004,.011749,0,'energy') > 2.7e-7
    for t in (0,.005,.01,.02):
        assert contrast(.004,t,2)>.003 and contrast(.004,t,3)<-.03
    assert contrast(.004,0,4)<-.0006 and contrast(.004,0,5)>.00044
    for r in data.values():
        assert abs(r['heat']-r['work']-r['energy'])<2e-13
        assert abs(r['density']/r['z']**3-r['energy'])<2e-13
        assert 0<r['slow']<=r['fast']<.688
        assert r['cosine']>.98 and r['jacobian']>.47
        assert r['exchange']<7e-7 and r['residual']<4e-10
    print('Contrasts and energy budgets checked for',len(data),'cases.',flush=True)


def solve(exe,k,mesh):
    d,t,b,kind = k
    n,a,res,last = mesh
    out = check_output([exe,*map(str,(n,a,res,d,t,b,kind,last))],text=True)
    rows = [list(map(float,line.split())) for line in out.splitlines()]
    assert len(rows)==4 and all(len(r)==24 and all(map(isfinite,r)) for r in rows)
    u,v = rows[-2:]
    assert max(abs(r[17]) for r in rows)<2e-6
    assert abs(v[22]-v[12])<3e-7 and abs(v[7]/v[6]-1)<5e-6
    assert v[18]>.46 and v[19]>.98 and 0<v[20]<8e-7 and v[21]<3e-9
    assert v[23]<.002 and 0<v[15]<=v[16]<.69
    values = [u[6],v[6],v[8],v[12],v[11],v[13],v[14],v[10],v[15],v[16]]
    return dict(zip((*metrics,'mass','slow','fast'),values,strict=True))


def cross(data):
    rows = read('grid.csv')
    for n,count in ((900,29),(1800,29),(2700,6)):
        block = {key(r):dict(r,early=r['earlier'],energy=r['density']/r['z']**3)
                 for r in rows if r['times']==n}
        assert len(block)==count
        ref = key_cases[0]
        raw = max(abs(data[k][m]/r[m]-1) for k,r in block.items() for m in metrics)
        gain = max(abs(data[k][m]/data[ref][m]-r[m]/block[ref][m])
                   for k,r in block.items() for m in metrics)
        print('Retarded resolution, cases, worst raw and contrast discrepancies',
              n,count,raw,gain,flush=True)
        assert max(raw,gain)<{900:7e-6,1800:5e-7,2700:1.5e-7}[n]


def replay(exe,data,mesh,keys):
    with ThreadPoolExecutor(2) as pool:
        trial = dict(zip(keys,pool.map(lambda k:solve(exe,k,mesh),keys),strict=True))
    columns = tuple(trial[keys[0]]) if mesh==standard else metrics
    worst = max(abs(data[k][m]/trial[k][m]-1) for k in keys for m in columns)
    print('Mesh, cases, largest fractional change',mesh,len(keys),worst,flush=True)
    assert worst<(1e-8 if mesh==standard else 4e-6)


if __name__=='__main__':
    if not __debug__ or argv[1:] not in ([],['--full'],['--refine'],['--compare']):
        raise SystemExit('Use python3 -IB verify.py [--full | --refine | --compare]')
    data = {key(r):r for r in read('results.csv')}
    assert len(data)==46
    compare(data)
    if '--compare' in argv:
        cross(data)
        raise SystemExit()
    with TemporaryDirectory() as folder:
        exe = Path(folder)/'rays'
        run(['g++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
             '-Wall','-Wextra','-Werror',str(base/'rays.cpp'),'-o',exe],check=True)
        if '--refine' in argv:
            for mesh in [(1000,16,96,.75),(1000,24,96,.8),(1400,16,144,.8)]:
                replay(exe,data,mesh,key_cases)
        elif '--full' in argv:
            replay(exe,data,standard,list(data))
        else:
            replay(exe,data,(600,12,64,.8),key_cases)
    print('All source-label checks passed.')
