"""Fit four endpoints on the training grid, then test at fixed parameters."""
import csv
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

root=Path(__file__).resolve().parent
lib=runpy.run_path(str(root/'run.py'))
with (root/'waves.csv').open() as f:
    target=next(r for r in csv.DictReader(f) if r['run']=='fine_disabled')
keys='R y energy stored'.split()

def endpoint(r):
    return [r['R'],r['y'],r['energy'],r['R']**3*r['rho']]

def difference(r):
    return [x-float(target[k]) for x,k in zip(endpoint(r),keys)]

def build(out,extra):
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'cone'
        subprocess.run(['c++','-O3','-std=c++17',str(root/'cone.cpp'),'-o',exe],check=True)
        def residual(p):
            return difference(lib['solve'](exe,[*p,.05,.045],2064,True))
        p=[.89,.83,.96,.95]
        for _ in range(4):
            b=residual(p)
            print('training',p,b,flush=True)
            cols=[]
            for i in range(4):
                q=p.copy()
                q[i]+=1e-5
                cols.append([(a-c)/1e-5 for a,c in zip(residual(q),b)])
            dp=lib['linear'](zip(*cols),b)
            p=[a-c for a,c in zip(p,dp)]
            assert all(0<x<1 for x in p)
        par=[*p,.05,.045]
        results=[]
        for n in [2064,4128,8256]+([16512] if extra else []):
            rows=lib['solve'](exe,par,n)
            d=rows[-1]
            first,D,*checks=lib['audit'](rows,par)
            results.append([n,*par,*endpoint(d),*difference(d),d['tau'],d['m'],d['storedQ'],
                            first,D,max(checks[:12]),checks[12],checks[13]])
            print(results[-1],flush=True)
        lib['save'](out,'steps f mu end w start width R y energy stored dR dy dE dU tau m storedQ first minD maxerr last angleerr',results)

def validate(rows):
    assert [d['steps'] for d in rows]==[2064,4128,8256]
    for d in rows:
        assert all(0<d[k]<1 and d[k]==rows[0][k] for k in 'f mu end w start width'.split())
        tol=1e-10 if d['steps']==2064 else 3e-6
        for k,err in zip(keys,['dR','dy','dE','dU']):
            assert abs(d[k]-float(target[k])-d[err])<1e-13 and abs(d[err])<tol
        assert d['minD']>.70 and d['last']<d['start']
        assert d['maxerr']<4e-6 and d['angleerr']<1e-7
        assert d['storedQ']>1.9*float(target['wallQ'])
        assert abs(d['m']-float(target['m']))>.1 and abs(d['tau']-float(target['tau']))>.001
    print('Four endpoints matched within grid tolerance. Clock, mass and charge differ.')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    if len(sys.argv)>1 and sys.argv[1]!='--check':
        build(Path(sys.argv[1]),'--extra' in sys.argv)
    else:
        saved=lib['read'](root/'four.csv')
        validate(saved)
        if sys.argv[1:]==['--check']:
            with tempfile.TemporaryDirectory() as tmp:
                out=Path(tmp)/'four.csv'
                build(out,False)
                replay=lib['read'](out)
                validate(replay)
                assert max(abs(a[k]-b[k]) for a,b in zip(saved,replay) for k in a)<5e-9
