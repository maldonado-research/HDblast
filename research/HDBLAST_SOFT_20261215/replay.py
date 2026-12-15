"""Recompute the results and compare all six tables and the offline chart."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def read(name, size):
    with (ROOT/(name+'.csv')).open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == size, name
    return [{k:(v if k == 'window' else float(v)) for k,v in row.items()}
            for row in rows]


def replay(write):
    for script in ('spectrum','audit','bounds','window','moments','cost'):
        extra = ['--write'] if write and script != 'audit' else []
        subprocess.run([sys.executable,'-I','-B','-u',str(ROOT/(script+'.py')),*extra],
                       check=True)
    sizes = dict(spectrum=1596,soft=12,bounds=4,window=8,moments=36,cost=4)
    tables = {name:read(name,size) for name,size in sizes.items()}
    tables['duration'] = read('../HDBLAST_PLASMA_20261215/duration',4)
    html = (ROOT.parents[1]/'site/soft/index.html').read_text()
    for key,name,cols in (
        ('spectrum','spectrum','eta window ratio kf'),
        ('budget','soft','eta window crossing_ratio energy_to_initial energy_below_crossing'),
        ('duration','duration','eta horizon')
    ):
        chart = json.loads(html.split('id="'+key+'">')[1].split('</script>')[0])
        assert chart == [[r[k] for k in cols.split()] for r in tables[name]], key

    for rate in (1e-10,1e-8,1e-6,1e-4):
        def matching(name):
            return [r for r in tables[name] if r['eta'] == rate]
        b, = matching('bounds')
        cost, = matching('cost')
        hann, = [r for r in matching('window') if r['window']=='hann']
        assert b['soft_pair_ratio'] < 7.38e-18 and b['slope_cap'] < .852
        assert len(matching('moments')) == 9
        for row in matching('moments'):
            assert row['energy_ratio'] >= cost['ratio_floor']
            assert math.isclose(row['log_coefficient'],hann['log_pair'],rel_tol=1e-10)
        assert {r['window'] for r in matching('soft')} == {'box','hann','odd'}
        for row in matching('soft'):
            assert 0 < row['crossing_ratio'] <= b['k_unit_edge']
            assert abs(row['slope']) <= b['slope_cap']
            for key in ('soft_count','soft_energy'):
                assert 0 < row[key] <= b[key]
    print('Verified',sum(sizes.values()),'rows in six tables and all 1612 chart inputs')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true',help='rebuild CSVs before comparison')
    replay(parser.parse_args().write)
