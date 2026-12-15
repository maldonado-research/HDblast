"""Recompute all nine tables, cross-check transfers and verify the public chart."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

ROOT=Path(__file__).resolve().parent


def replay(write):
    for script in ('cycles','proof','retention','independent','dirac','uv','late','bridge'):
        extra=['--write'] if write and script!='independent' else []
        subprocess.run([sys.executable,'-I','-B','-u',str(ROOT/(script+'.py')),*extra],
                       check=True)
    sizes=dict(cycles=840,eligible=120,proof=1200,retention=80,dirac=128,uv=128,late=360,bridge=600,occupied=18)
    for name,n in sizes.items():
        with (ROOT/(name+'.csv')).open() as f:
            if len(list(csv.DictReader(f)))!=n:
                raise ValueError(name)
    html=(ROOT.parents[1]/'site/sequence/index.html').read_text()
    values=json.loads(html.split('id="cycles">')[1].split('</script>')[0])
    with (ROOT/'cycles.csv').open() as f:
        cols='lam cycle gas_fraction visible_fraction delta_flash K_next'.split()
        source=[[float(r[k]) for k in cols] for r in csv.DictReader(f)]
    if source!=values:
        raise ValueError('interactive data differ from cycles.csv')
    print('Verified',sum(sizes.values()),'rows,',len(values),'chart sources')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true',help='rebuild CSVs before comparison')
    replay(parser.parse_args().write)
