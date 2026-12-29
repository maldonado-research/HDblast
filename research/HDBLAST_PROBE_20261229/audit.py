"""Read-only checks on the recorded quantum launches and matched controls."""
from pathlib import Path
import csv
from collections import defaultdict
from math import isfinite

root=Path(__file__).resolve().parent
import sys
sys.path.insert(0,str(root))
from reproduce import cases
if not __debug__:
    raise SystemExit("Keep assertions enabled")


def read(name):
    with (root/(name+'.csv')).open() as f:
        out=[]
        for row in csv.DictReader(f):
            for k in row.keys()-{'run','src','tag','stage'}:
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
    assert abs(H-r['Wtrace']-r['Wr'])<1.3e-5
    assert abs(H/4-r['inward']+r['outward']-r['pdv'])<5.e-6
    assert r['inward']<=r['outward'] and r['pdv']>=0


def audit():
    steps=group("passes")
    paths=group("pulses")
    rows=read("results")
    runs={r['run']:r for r in rows}
    assert len(rows)==len(runs)==26 and set(runs)==set(cases)==set(steps)==set(paths)
    assert sum(map(len,steps.values()))==119
    worst=[0.]*3
    for label,r in runs.items():
        b=r['b']
        assert label==f"{r['src']}{int(r['g'])}b{int(b)}_{r['tag']}"
        ledger(r)
        assert abs(r['K0']+r['chi0']-r['G'])<1e-10
        assert abs(r['K']+r['chi']-r['G']-r['H'])<1e-10
        assert min(r['K'],r['chi'],r['G'],r['free'])>=-1e-10
        assert abs(r['k4']**2-(1.125+r['rho4'])**2+1+1/16-r['m4']/256)<1e-10
        for k,t in dict(norm=5e-12,residual=1e-9,kdef=1e-6,mdef=1.3e-4,workdef=6e-10,
                        hdef=1.2e-5,properdef=5.e-6).items():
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

    assert all(x<t for x,t in zip(worst,[2.5e-4,3.4e-4,6e-5]))
    print('Quantum cases',len(rows),'midpoint errors',worst)
    spectra=defaultdict(list)
    for x in read('schmidt'):
        a=spectra[x['run'],x['stage']]
        assert x['i']==len(a) and x['value']>=0
        a.append(x['value'])
    assert len(spectra)==2*len(runs)
    for k,r in runs.items():
        for st,key in [('ground','purity0'),('final','purity')]:
            a=spectra[k,st]
            assert a==sorted(a,reverse=True) and abs(sum(a)-1)<1.e-10
            assert abs(sum(t*t for t in a)-r[key])<1.e-10
    expect={(f'{k}_{t}',st) for k in cases for t in cases[k] for st in ('ground','pulse')}
    m=defaultdict(list)
    for x in read('moments'):
        m[x['run'],x['stage']].append(x)
    out=read('release')
    assert len(out)==len(expect)==130 and set(m)==expect=={(x['run'],x['stage']) for x in out}
    for x in out:
        k,t=x['run'].rsplit('_',1)
        r=runs[k]
        assert x['T']==int(t)/1000 and x['steps']==int(t)/(1 if k.endswith('_time') else 2)
        ground=x['stage']=='ground'
        assert abs(x['H']-(0 if ground else r['H']))<1e-10
        assert abs(x['W']-x['raw']-r['G'])<1e-10
        assert abs(x['K']+x['free']-x['W']-x['H']-x['defect'])<1e-10
        assert abs(x['defect'])<2.5e-5
        assert 0<x['top']<=1+1e-10 and x['top']**2<=x['purity']+1e-10<=x['top']+2e-10
        if not x['T']:
            for key in ('free','K','purity'):
                assert abs(x[key]-r[key+('0' if ground else '')])<1.e-10
            assert abs(x['top']-spectra[k,'ground' if ground else 'final'][0])<1.e-10
        a=m[x['run'],x['stage']]
        assert [v['n'] for v in a]==list(range(1,int(r['M'])+1))
        energy=0
        for v in a:
            n,Q,P,C=[v[z] for z in ('n','Q','P','C')]
            assert Q>0 and P>0 and Q*P-C*C>=.25-1.e-9
            energy+=n*n*(P+n*n*Q-n)/2
        assert abs(energy-x['free'])<1.e-10
        if not r['g']:
            assert abs(energy)+abs(x['W'])<1.e-9
    print('Releases',len(out),'maximum absolute defect',max(abs(x['defect']) for x in out))


if __name__=='__main__':
    audit()
