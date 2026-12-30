"""Compile the inward-ray calculation and record convergence, fits and balances."""
from pathlib import Path
import csv
import math
import subprocess
import sys
import tempfile
import runpy

root=Path(__file__).resolve().parent

save=runpy.run_path(str(root/'wave.py'))['save']


def read(path):
    with path.open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]

def run(exe,refl,n):
    file=exe.parent/'case.csv'
    with file.open('w') as f:
        subprocess.run([exe,root/'launch.csv',str(refl),str(n)],stdout=f,check=True)
    d=read(file)
    assert len(d)==n+1
    return d

def bisect(exe,target,n=2064):
    l,h=.5,1.
    assert run(exe,l,n)[-1]['R']<target<run(exe,h,n)[-1]['R']
    for _ in range(19):
        mid=(l+h)/2
        if run(exe,mid,n)[-1]['R']<target:
            l=mid
        else:
            h=mid
    return (l+h)/2

def verify(rows):
    b=rows[0]
    t0=b['Sigma']*b['s']**3
    x=y=0.
    err=[0.]*10
    for i,d in enumerate(rows):
        if i:
            e=rows[i-1]
            x+=.5*(d['u']-e['u'])*(math.sqrt(d['out']-d['back'])+math.sqrt(e['out']-e['back']))
            y+=.5*(d['tau']-e['tau'])*(math.sqrt(d['R']**3*(d['j']+d['P'])/2)
                                      +math.sqrt(e['R']**3*(e['j']+e['P'])/2))
        defects=[d['ms']-d['mInner'],d['m']-d['mOuter'],d['k']-d['kCheck'],
                 d['Sigma']*d['s']**3+d['fresh']+d['sourceWork']-t0,
                 d['rho']*d['R']**3-d['energy']+d['wallWork'],
                 d['freshQ']-d['storedQ']-d['chargeGap'],d['ampGap']-d['amplitude'],
                 d['rayError'],d['out']-d['C']**2*d['R']**3*(d['P']+d['j'])/2,
                 d['impulse']-d['fresh']-2*d['hit']]
        err=[max(t,abs(q)) for t,q in zip(err,defects)]
        assert min(d[k] for k in ['spacing','b','ms','Sigma','k','C'])>0
        assert d['back']>=0 and d['P']>=abs(d['j']) and d['Ps']>=0
    return [y/x,*err]

def main(dest,extra=False):
    with (root/'waves.csv').open() as f:
        wave=next(row for row in csv.DictReader(f) if row['run']=='fine_disabled')
    match=float(wave['R'])
    labels='s y Sigma R tau rho k ms m energy wallWork sourceWork fresh incident returned hit storedQ freshQ chargeGap impulse loadR'.split()
    tab,paths=[],[]
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'streams'
        subprocess.run(['c++','-O3','-std=c++17','-Wall','-Wextra','-pedantic',
                        str(root/'streams.cpp'),'-o',exe],check=True)
        fit=bisect(exe,match)
        for n in ([2064,4128,8256,16512] if extra else [2064,4128,8256]):
            for f in [0.,.5,fit,1.]:
                gas=run(exe,f,n)
                d=gas[-1]
                q=verify(gas)
                ret=next((r['u'] for r in gas if r['back']>0),-1)
                print(n,f,d['R'],d['y'],q[0],max(q[1:]),flush=True)
                tab.append((n,f,ret,*(d[x] for x in labels),*q))
                if n==8256:
                    for r in gas[::32]:
                        paths.append((f,*(r[k] for k in 'u s y R tau rho k m energy loadR back'.split())))
    save(dest/'dust.csv','steps f first '+' '.join(labels)+' ratio inner outer kerr source wall charge amp ray power thrust',tab)
    save(dest/'paths.csv','f u s y R tau rho k m energy loadR back',paths)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    if sys.argv[1:]==['--check']:
        with tempfile.TemporaryDirectory() as dest:
            main(Path(dest))
            for name in ('dust.csv','paths.csv'):
                v=read(root/name)
                w=read(Path(dest)/name)
                assert len(v)==len(w) and v[0].keys()==w[0].keys()
                peak=max(abs(r[k]-t[k]) for r,t in zip(v,w) for k in r)
                print(name,'largest absolute difference',peak)
                assert peak<2.e-9
    else:
        main(Path(sys.argv[1]),'--extra' in sys.argv)
