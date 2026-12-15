"""Recompute every comparison, then check cross-table identities and site data."""
import argparse
import csv
import json
from math import isclose, log, sqrt
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent


def table(name,n):
    with (ROOT/(name+'.csv')).open() as f:
        rows=[{k:(v if k=='clock' else float(v)) for k,v in row.items()}
              for row in csv.DictReader(f)]
    assert len(rows)==n,name
    return rows


def replay(write):
    for name in ['clock','certificate','static','ledger','ramps','ensemble']:
        more=['--write'] if write and name!='certificate' else []
        subprocess.run([sys.executable,'-I','-B','-u',str(ROOT/(name+'.py')),*more],
                       check=True)
    sizes=dict(clock=112,contact=120,static=70,ledger=8,moving=10,ramps=24,ensemble=16)
    t={name:table(name,n) for name,n in sizes.items()}
    times=[r['horizon'] for r in table('../HDBLAST_PLASMA_20261215/duration',4)]
    assert sorted({r['T'] for r in t['ensemble']},reverse=True)==times
    assert sorted({r['T'] for r in t['ramps']},reverse=True)==times
    for r in t['ensemble']:
        assert isclose(r['W1']-r['B1'],r['excess'],rel_tol=1e-9)
        assert isclose(r['W2']-r['B2'],r['excess'],rel_tol=1e-9)
        assert isclose(r['B2']-r['B1'],log(2)*r['C'],rel_tol=1e-7)
    v=sqrt(.9996)
    for r in t['clock']:
        assert -1<r['mean_shift']<r['K_gap']
        if isclose(r['speed'],v) and r['K_gap']==.42:
            if r['dL']==8:
                assert .14657<r['excess']<.14658
            if r['dL']==16:
                assert -.04129<r['excess']<-.04128
    for r in t['contact']:
        assert isclose(r['conversion']+r['T']+r['R'],1,rel_tol=1e-11)
        if r['K_gap']==.5:
            assert (r['b']==0 and r['mean_shift']>0) or (r['b']==1 and r['mean_shift']<0)
    html=(ROOT.parents[1]/'site/work/index.html').read_text()
    chart=json.loads(html.split('id="ramps">')[1].split('</script>')[0])
    fields='T alpha tau N E R Delta ratio scaled_Delta'.split()
    assert chart==[[r[k] for k in fields] for r in t['ramps']]
    print('Verified',sum(sizes.values()),'rows in seven tables and all 24 chart cases')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true',help='regenerate tables before comparison')
    replay(parser.parse_args().write)
