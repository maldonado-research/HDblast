"""Run the five calculations, compare the six CSVs and check the offline chart."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def read(name,size):
    with (ROOT/(name+'.csv')).open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows)==size, name
    return rows


def replay(write):
    for script in ('bound','source','equilibrium','onset','duration'):
        extra = ['--write'] if write else []
        subprocess.run([sys.executable,'-I','-B','-u',str(ROOT/(script+'.py')),*extra],
                       check=True)
    sizes = dict(bound=388,source=56,equilibrium=384,threshold=12,onset=20,duration=4)
    tables = {name:read(name,size) for name,size in sizes.items()}
    assert Counter(r['regime'] for r in tables['equilibrium'])==dict(
        smooth=20,soft=225,below_floor=139)
    html = (ROOT.parents[1]/'site/plasma/index.html').read_text()
    for key,name,cols in (
        ('bound','bound','eta n leptons capacity V floor min_removed'),
        ('endpoint','threshold','eta Y Y_pauli Y_smooth min_pair_loss_pauli min_pair_loss_smooth')
    ):
        chart = json.loads(html.split('id="'+key+'">')[1].split('</script>')[0])
        expected = [[float(r[k]) for k in cols.split()] for r in tables[name]
                    if r.get('channel','vacuum')=='vacuum']
        assert chart==expected, key
    for rate in (1e-10,1e-8,1e-6,1e-4):
        def at_rate(name):
            return [r for r in tables[name] if float(r['eta'])==rate]
        late = at_rate('bound')[-1]
        end, = [r for r in at_rate('threshold') if r['channel']=='vacuum']
        assert math.isclose(float(late['floor']),float(end['Y_pauli']),rel_tol=1e-10)
        assert math.isclose(float(late['V']),float(end['Y']),rel_tol=2e-5)
        free = at_rate('source')[0]
        closed = [r for r in at_rate('onset') if float(r['loss_coeff'])==0]
        assert [float(r['threshold']) for r in closed]==[1,10,100]
        one = closed[0]
        assert float(one['deadline']) < float(free['first_H_lower'])
        assert float(free['first_H_upper']) < float(free['first_L_lower'])
        assert float(one['visible_bound']) < 7e-13 and float(one['mean_delta']) < .0063
        assert float(one['phase_max']) < 2*math.pi
        if rate>1e-10:
            assert float(one['coherence_floor']) > .987
        for row in at_rate('onset'):
            assert 0 < float(row['k_min']) < float(row['k_max'])
            assert float(row['early_gap'])>0 and float(row['late_gap'])>0
    print('Verified',sum(sizes.values()),'rows in six tables and all 392 chart inputs')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true',help='rebuild CSVs before comparison')
    replay(parser.parse_args().write)
