"""Replay the band calculations and verify the offline chart."""
import csv
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys

for key in ('OPENBLAS', 'MKL', 'NUMEXPR', 'OMP'):
    os.environ[key+'_NUM_THREADS'] = '1'
import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    for name in ('short', 'multi', 'chain', 'finite', 'independent', 'overlap', 'area', 'walsh', 'volume', 'slab', 'seriescheck', 'density'):
        subprocess.run([sys.executable, '-I', '-B', str(HERE/(name+'.py'))], check=True)
    ref = runpy.run_path(str(HERE/'delay.py'))
    with (HERE/'delay.csv').open(encoding='utf8', newline='') as stream:
        header, *stored = csv.reader(stream)
    assert header == ref['HEADER'] and len(stored) == 253
    computed = list(ref['samples']())
    assert [r[:3] for r in computed] == [r[:3] for r in stored]
    np.testing.assert_allclose(np.array(stored, float), np.array(computed, float),
                               atol=1e-10, rtol=1e-11)
    html = (HERE.parents[1]/'site/delay/index.html').read_text(encoding='utf8')
    embedded = html.split('<script type="application/json" id="counts">')[1].split('</script>')[0]
    assert json.loads(embedded) == stored and 'zenodo.org/records/25245465' in html
    assert all(marker in html for marker in ('id="three"', 'id="area"', 'overlap.md', 'capacity.md', 'slab.md'))
    print('Verified 253 rows, 759 pulse counts and embedded chart data')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
