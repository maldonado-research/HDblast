"""Audit the saved comparison independently with the standard library."""
import csv
import math
from pathlib import Path

if not __debug__:
    raise SystemExit('Enable assertions')
root=Path(__file__).resolve().parent


def read(name):
    with (root/(name+'.csv')).open() as stream:
        rows=list(csv.DictReader(stream))
    return [{k: v if k in ('method','law','source') or v=='' else float(v)
             for k,v in row.items()} for row in rows]


def unique(rows,fields):
    result={tuple(x[k] for k in fields):x for x in rows}
    assert len(result)==len(rows)
    return result


s=unique(read('summary'),['method','cells','law'])
b=unique(read('balances'),['method','cells','law','source'])
profiles=read('profiles')
targets=read('target')
assert [len(x) for x in [s,b,profiles,targets]]==[31,62,1010,111]
def near(x,y):
    return math.isclose(x,y,rel_tol=2e-11,abs_tol=2e-12)


for key,d in s.items():
    method,n,law=key
    for source in 'AB':
        t=b[(*key,source)]
        for field in ('reserve','X_energy','work','in_energy','back_energy','rho','k'):
            assert t[field]>=-1.e-13
        e=t['in_energy']-t['back_energy']-64*t['rho']-t['work']-t['X_energy']-t['reserve']
        assert near(e,t['balance']) and abs(e)<3e-9
        for col,bound in [('energy_error',3e-9),('mass_error',1.1e-5),
                          ('charge_error',2.3e-7),('k_error',7e-8)]:
            assert 0<=t[col]<bound
        if method=='uniform':
            assert t['bilinear']<4e-10
        else:
            assert t['source_mass_error']<2e-8 and t['source_energy_error']<3e-9
        if law=='fit':
            assert 35<t['sampled_rate']<36 and t['max_target_miss_percent']<.00051
            if source=='A':
                assert 4.1<t['last_before_loss']<t['first_loss']<4.19
            else:
                assert t['first_loss']==''
        if law in ('slow','high','both'):
            assert t['sampled_rate']==''
            lo,hi={'slow':(2.91,2.95),'high':(3.67,3.71),'both':(2.85,2.89)}[law]
            assert lo<t['first_loss']<hi
    d0=d['D375']
    bounds={'direct':(.105,.108),'half':(.071,.073),'phase':(-.048,-.046),
            'slow':(-.047,-.045),'leak':(-.0009,-.0008),'high':(.066,.068),'both':(-.014,-.012)}
    if law in bounds:
        lo,hi=bounds[law]
        assert lo<d0<hi
    if law in ('mixed','simple'):
        assert d['maxabsDensity']<1e-8
    if law=='fit':
        assert d['maxabsDensity']<.00003 and .00165<d['dk375']<.00167
print('62 energy budgets, residual bounds and release tests passed')
nodes=[list(x.values()) for x in targets]
assert all(near(r,3+i/100) and min(q,d)>0 for i,(r,q,d) in enumerate(nodes))
for (r,q,d),(u,v,w) in zip(nodes,nodes[1:]):
    assert 3*(v-q)>(u-r)*(d+w)
assert 5*nodes[0][1]>nodes[0][2]
for law in set(row['law'] for row in profiles):
    p=[row for row in profiles if row['law']==law]
    z=s['inverse',320,law]
    assert len(p)==101
    for i,t in enumerate(p):
        assert near(t['R'],3+i/100)
        d=100*(t['rhoA']*p[0]['rhoB']/(t['rhoB']*p[0]['rhoA'])-1)
        assert near(t['D'],d) and near(t['dk'],100*(t['kA']/t['kB']-1))
        if i and i%25==0:
            assert near(z['D'+str(300+i)],d)
        if law in ('fit','direct'):
            for col in (['rhoA','rhoB'] if law=='fit' else ['rhoB']):
                assert abs(t[col]*t['R']**4/nodes[i][1]-1)<5.1e-6
    assert near(z['maxabsD'],max(abs(t['D']) for t in p))
    assert near(z['dk375'],p[75]['dk'])
    if ('uniform',320,law) in s:
        u=s['uniform',320,law]
        assert max(abs(z[k]-u[k]) for k in ['D325','D350','D375','D400'])<.00023
print('1,010 samples, 111 target nodes and common 320-cell comparisons passed')
