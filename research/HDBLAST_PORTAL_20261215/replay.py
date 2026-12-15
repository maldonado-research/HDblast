"""Recompute all eight tables, cross-check transfers and verify the public chart."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent


def replay(write):
    for script in ('trace','flavor','mixing','transport','equilibrium','check'):
        extra=['--write'] if write and script!='check' else []
        subprocess.run([sys.executable,'-I','-B','-u',str(ROOT/(script+'.py')),*extra],
                       check=True)
    sizes=dict(trace=120,flavor=32,mixing=12,history=1164,runs=96,grids=36,clock=24,match=120)
    for name,n in sizes.items():
        with (ROOT/(name+'.csv')).open() as f:
            if len(list(csv.DictReader(f)))!=n:
                raise ValueError(name)
    html=(ROOT.parents[1]/'site/portal/index.html').read_text()
    values=json.loads(html.split('id="history">')[1].split('</script>')[0])
    with (ROOT/'history.csv').open() as f:
        cols='eta channel n field gas visible temp'.split()
        source=[[r[k] if k=="channel" else float(r[k]) for k in cols] for r in csv.DictReader(f)]
    if source!=values:
        raise ValueError('interactive data differ from history.csv')
    print('Verified',sum(sizes.values()),'rows,',len(values),'chart sources')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true',help='rebuild CSVs before comparison')
    replay(parser.parse_args().write)
