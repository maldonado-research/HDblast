"""Check the launch ledger, frozen-score failure, and rational jitter certificates."""
from pathlib import Path
from math import isfinite
import csv
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import jitter

grids=('pilot','time','mesh','middle','shift','wide')
names=('control','centered','offset')


def table(key):
    with (here/(key+'.csv')).open() as f:
        yield from csv.DictReader(f)


def ledger(key):
    rows=list(table(key))
    out={r['run']:{k:float(v) for k,v in r.items() if k!='run'} for r in rows}
    assert len(out)==len(rows) and all(isfinite(v) for x in out.values() for v in x.values())
    return out


def main():
    wall=ledger('wall')
    states=ledger('states')
    scores=ledger('score')
    passes=list(table('passes'))
    crossings=list(table('crossings'))
    assert list(states)==[g+'_'+n for g in grids for n in names]
    assert scores.keys()==states.keys() and len(wall)==12
    assert jitter.verify(here/'pairs.csv')==list(states)
    for g in grids:
        c=states[g+'_control']
        assert abs(c['H'])<1.e-10 and c['free']>15 and c['E4']>6
        for n in names:
            run=g+'_'+n
            s=states[run]
            z=scores[run]
            assert s['residual']<1.1e-9 and s['ground']==c['ground']
            assert abs(s['H']+s['ground']-s['pump4']-s['chi4'])<1.e-9
            assert abs(sum(s[f'E{i}'] for i in range(1,5))-s['free'])<1.e-8
            assert max(s[f'tail{i}'] for i in range(1,5))<.04
            assert abs(s['K']+s['free']-s['H']-s['W']-s['defect'])<1.e-9
            assert abs(s['defect'])<7.e-5 and s['W']>s['H']>=-1.e-10
            assert 0<s['top']**2<=s['purity']+1.e-10 and s['purity']<=s['top']<1
            assert z['z28']>.2 and z['free']==s['free']
            if n=='control':
                continue
            key=g+str(int(n=='offset'))
            w=wall[key]
            assert w['norm']<1.e-10 and w['peak']>=s['H']
            seq=[r for r in passes if r['run']==key]
            assert 2<=len(seq)<=12 and float(seq[-1]['change'])<1.e-8
            assert abs(float(seq[-1]['H'])-s['H'])<1.e-9
            assert abs(float(seq[-1]['eta'])-w['eta'])<1.e-9
            assert abs(w['k4']**2-((1.125+w['rho4'])**2-1-1/16+w['m4']/256))<1.e-8
            assert abs(s['H']-w['Wtrace']-w['Wr'])<6.e-5
            assert abs(s['H']/4-w['inward']+w['outward']-w['pdv'])<3.e-5
            assert w['kdef']<9.e-7 and w['mdef']<.00012 and w['workdef']<3.e-9
            if n=='centered':
                assert 0<s['H']<.5 and z['L20']<0
            else:
                assert 3<s['H']<4
        for case in ('raw','equal8'):
            r={(x['A'],x['B']) for x in crossings if x['grid']==g and x['case']==case}
            assert ('offset','centered') in r
            assert all((name,'vacuum') in r for name in names)
    assert max(float(r['slope']) for r in table('gap'))<4900
    assert scores['middle_control']['L15']<0<scores['shift_control']['L15']
    for n in names:
        for key in ('free','H','E4'):
            a=states['pilot_'+n][key]
            assert abs(a-states['time_'+n][key])<.001
            assert abs(a-states['mesh_'+n][key])<.001
    print('Checked',len(wall),'coupled launches and',len(states),'release states')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
