"""Algebraic checks on the supplied numerical experiments, standard library only."""
from collections import defaultdict
from pathlib import Path
import csv
from math import isfinite, sqrt, hypot

root=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Enable assertions')

def read(name):
    rows=defaultdict(list)
    with (root/(name+'.csv')).open() as f:
        for d in csv.DictReader(f):
            for k in d.keys()-{'run','status'}:
                d[k]=float(d[k])
                assert isfinite(d[k])
            rows[d['run']].append(d)
    return dict(rows)

def single(name):
    rows=read(name)
    assert all(len(v)==1 for v in rows.values())
    return {k:v[0] for k,v in rows.items()}

def agree(x,y,tol=2e-10):
    assert abs(x-y)<tol,(x,y,tol)

def junction(R,k,m,rho):
    assert R>2 and m>0 and rho>0 and k>0
    agree(k*k,(1.125+rho)**2-1-R**-2+m/R**4)

grids=['pilot','time','mesh','middle','shift']
cases=['disabled','centered','offset']
keys={g+'_'+c for g in grids for c in cases}
wall=single('wall')
results=single('results')
paths=read('path')
moments=read('moments')
passes=read('passes')
assert all(set(r)==keys for r in (wall,results,paths,moments,passes))

for name in sorted(keys):
    w=wall[name]
    r=results[name]
    steps=passes[name]
    assert [d['iteration'] for d in steps]==list(range(1,len(steps)+1))
    assert steps[-1]['change']<1e-8 and w['residual']<1e-7
    assert w['Xlate']<0 and 0<w['lastGate']<w['eta']<w['eta4']
    assert w['chiLeft']>.002 and r['readAt']<w['etaMax']
    assert w['norm']<1e-9 and w['initial']==0
    assert w['kdef']<2e-6 and w['mdef']<5e-4 and w['workdef']<2e-9
    assert w['loaddef']<1.1e-5 and w['properdef']<2e-5 and w['hdef']<5e-5
    agree(w['H'],w['Wtrace']+w['Wr'],5e-5)
    agree(w['flux']+w['work'],w['proper'],2e-9)
    agree(w['rho']*w['R']**3,w['proper'])
    agree(w['D'],5*w['speed']**4)
    agree(w['pbar'],w['speed']**3)
    agree(w['D'],r['D'])
    agree(w['H'],r['H'])
    junction(w['R'],w['k'],w['m'],w['rho'])
    junction(r['Rend'],r['kend'],r['mend'],r['rhoEnd'])
    assert r['rhoEnd']*r['Rend']**4/1e-4>r['D']+r['H']
    agree(w['eta']+r['T'],r['etaEnd'])
    agree(r['stroke']/w['speed'],r['fixedDuration'])
    assert r['norm']<1e-9 and r['pmin']>0 and r['minD']>0
    assert w['R']<4<r['Rend']<w['Rmax'] and 0<r['W']<r['D']
    assert 0<r['purity']<1 and r['maxDef']<4e-5
    agree(r['D']-r['left'],r['W'])
    agree(r['free']+r['K']-w['H']-r['W'],r['balance'])
    assert abs(r['balance'])<=r['maxDef']+1e-10
    path=paths[name]
    assert path[0]['s']==0 and path[-1]['g']==0
    assert all(a['s']<b['s'] and a['g']>=b['g'] for a,b in zip(path,path[1:]))
    for i,z in enumerate(path):
        agree(i*r['step'],z['t'])
        x=min(1,z['s']/r['stroke'])
        agree(z['g'],10*(1-x)**3*(1+3*x+6*x*x))
        assert z['p']>0
        agree(z['D'],5*(3*z['p']/20)**(4/3))
        agree(z['defect'],z['D']+z['H']-r['D']-r['H'])
    agree(path[-1]['D'],r['left'])
    agree(min(z['D'] for z in path),r['minD'])
    agree(max(abs(z['defect']) for z in path),r['maxDef'])
    agree(path[-1]['t']+w['eta'],r['readAt'])
    assert [q['n'] for q in moments[name]]==[1,2,3,4]
    for z in moments[name]:
        n=int(z['n'])
        Q,P,C=z['Q'],z['P'],z['C']
        det=P*Q-C*C
        assert det>=.25-1e-9 and P>0 and Q>0
        agree(n*n*(P+n*n*Q-n)/2,r['E'+str(n)])
        agree(n*n*((P+n*n*Q)/2-n*sqrt(det)),z['recoverable'])
        agree(hypot(P-n*n*Q,2*n*C)/(P+n*n*Q),z['squeezing'])
        assert 0<z['squeezing']<1 and 0<r['tail'+str(n)]<1
    agree(sum(r['E'+str(n)] for n in range(1,5)),r['free'])
    agree(sum(q['recoverable'] for q in moments[name]),r['recoverable'])
    assert .5*r['free']<r['recoverable']<r['free']

for g in grids:
    no,c,o=[results[g+'_'+t] for t in cases]
    assert no['H']==0 and o['H']>c['H']>0
    assert no['free']>c['free']
    print(g,'free energies',*[round(r['free'],5) for r in (no,c,o)])
seed=single('seed')
assert set(seed)=={'pilot_'+c for c in cases}
for name,z in seed.items():
    agree(z['initial'],5e-12,1e-22)
    assert z['left']>0 and abs(z['balance'])<4e-5
    agree(z['D'],results[name]['D'],.015)
    agree(z['free'],results[name]['free'],.005)
for c in cases:
    r=results['pilot_'+c]
    for grid,tol in (('time',.001),('mesh',.0001)):
        for k in ['D','H','W','free']:
            agree(r[k],results[grid+'_'+c][k],tol)
share=read('share')
assert set(share)=={g+'_'+c for g in ('pilot','time','middle','shift') for c in cases}
for name,v in share.items():
    assert [r['factor'] for r in v]==[1,2]
    for r in v:
        if name.endswith('_centered'):
            assert r['status']=='complete' and 4.9<r['remaining']<9.8 and abs(r['defect'])<1e-5
        else:
            assert r['status']=='boundary' and .55<r['progress']<.82
print('Wall, feedback, clock, energy, seed, half-share and covariance checks passed.')
