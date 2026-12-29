"""Read-only checks on the recorded quantum launches and matched controls."""
from pathlib import Path
import csv
from collections import defaultdict
from math import isfinite

root=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Keep assertions enabled")


def read(name):
    with (root/(name+'.csv')).open() as f:
        out=[]
        for row in csv.DictReader(f):
            for k in row.keys()-{'run','src','tag'}:
                row[k]=float(row[k])
                assert isfinite(row[k])
            out.append(row)
        return out


def group(name):
    a=defaultdict(list)
    for r in read(name):
        a[r['run']].append(r)
    return a


def ledger(r):
    H=r['H']
    assert abs(H-r['Wtrace']-r['Wr'])<3e-7
    assert abs(H/4-r['inward']+r['outward']-r['pdv'])<1.2e-7
    assert r['inward']<=r['outward'] and r['pdv']>=0


def audit():
    steps=group("passes")
    paths=group("pulses")
    rows=read("results")
    runs={r['run']:r for r in rows}
    assert len(rows)==len(runs)==40 and set(runs)==set(steps)==set(paths)
    assert sum(map(len,steps.values()))==185
    worst=[0.]*3
    for label,r in runs.items():
        b=r['b']
        assert label==f"{r['src']}{int(r['g'])}b{int(b)}_{r['tag']}"
        ledger(r)
        assert abs(r['K0']+r['chi0']-r['G'])<1e-10
        assert abs(r['K']+r['chi']-r['G']-r['H'])<1e-10
        assert min(r['K'],r['chi'],r['G'],r['free'])>=-1e-10
        assert abs(r['k4']**2-(1.125+r['rho4'])**2+1+1/16-r['m4']/256)<1e-10
        for k,t in dict(norm=5e-12,residual=1e-9,kdef=1e-6,mdef=1.3e-4,workdef=2e-10,
                        hdef=3e-6,properdef=1.2e-6).items():
            assert 0<=r[k]<t,(label,k)
        it=steps[label]
        assert [q['iteration'] for q in it]==list(range(1,len(it)+1))
        assert it[-1]['change']<1e-8 and abs(it[-1]['eta']-it[-2]['eta'])<1e-10
        assert abs(it[-1]['H']-r['H'])<1e-9
        path=paths[label]
        assert len(path)==1+r['steps']
        assert path[0]['F']==path[-1]['F']==0 and max(q['F'] for q in path)>0
        assert abs(path[0]['R']-2)<1e-10 and abs(path[-1]['R']-4)<1e-10
        assert abs(path[0]['H0'])<1e-10 and abs(path[-1]['H0']-r['H'])<1e-10
        assert min(x['Y2']-x['mean']**2 for x in path)>0
        if not b:
            assert max(abs(x['mean']) for x in path)<1e-10
        if not r['g']:
            assert abs(r['chi'])<1e-10 and abs(r['purity']-1)<1e-10
        # Independent midpoint integration on the much sparser quantum samples.
        w=y=v=0.
        for l,t in zip(path,path[1:]):
            assert l['eta']<t['eta'] and l['R']<t['R']
            R,F,x,q=[(l[k]+t[k])/2 for k in ('R','F','mean','Y2')]
            df=.5*R**2*(q-2*R*b*x+(R*b)**2)*(t['F']-l['F'])
            dr=R*F*(q-3*R*b*x+2*(R*b)**2)*(t['R']-l['R'])
            w+=df
            y+=dr
            v+=df/R
        diffs=(w-r['Wtrace'],y-r['Wr'],v-r['inward']+r['outward'])
        worst=[max(old,abs(err)) for old,err in zip(worst,diffs)]
    assert all(x<t for x,t in zip(worst,[1e-4,1.8e-4,2e-5]))
    print('Quantum cases',len(rows),'midpoint errors',worst)
    control=read('mean')
    assert len({(a['g'],a['b'],a['M']) for a in control})==len(control)==12
    for a in control:
        ledger(a)
        if not a['b']:
            assert a['H']==a['chi']==0.
        if not a['g']:
            assert abs(a['chi'])<1e-11
        if a['g']==10 and a['b']:
            q=runs['B10b1_'+('base' if a['M']==1 else 'wide')]
            print('Levels',int(a['M']),'classical and quantum field fractions',
                  a['chi']/a['H'],(q['chi']-q['chi0'])/q['H'])
            assert q['chi']-q['chi0']<a['chi']
    print('Classical controls',len(control))


if __name__=='__main__':
    audit()
