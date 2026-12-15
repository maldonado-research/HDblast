"""Reproduce the crossing, kinetic, angular, late-time and vacuum results."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import crossings
import kinetic
import later
import return_test


def run(write):
    crossings.main(write)
    kinetic.main(write)
    subprocess.run([sys.executable, '-I', '-B', str(ROOT/'radiative.py')]
                   + (['--write'] if write else []), check=True)
    later.main(write)
    return_test.main(write)
    for name in ('bound', 'mode', 'cap', 'independent'):
        opts = ['--turns'] if name=='bound' else []
        if write and name!='independent':
            opts.append('--write')
        subprocess.run([sys.executable, '-I', '-B', str(ROOT/(name+'.py')), *opts], check=True)
    counts = dict(crossings=45,turns=720,species=360,matching=144,later=1080,bound=45,
                  mode=52,cap=135,weak=320,radiative=45,return_test=40)
    for name,count in counts.items():
        path = ROOT/('return.csv' if name=='return_test' else name+'.csv')
        with path.open() as f:
            crossings.require(len(list(csv.DictReader(f)))==count, name)
    page = ROOT.parents[1]/'site/crossing/index.html'
    data = json.loads(page.read_text().split('id="turns">')[1].split('</script>')[0])
    cols = ('drag','N','lam','delta_flash','visible_fraction','gas_fraction','scalar_fraction')
    rows = crossings.read(ROOT/'turns.csv') + crossings.read(ROOT/'species.csv')
    crossings.require(data==[[r[k] for k in cols] for r in rows], 'interactive inputs')
    strong = [r for r in rows if r['drag']==.3]
    crossings.require(len(strong)==960 and all(.5054 < r['delta_flash'] < .6395
                                                for r in strong), 'range')
    print('Verified',sum(counts.values()),'rows and',len(rows),'chart inputs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate model CSVs')
    run(parser.parse_args().write)
