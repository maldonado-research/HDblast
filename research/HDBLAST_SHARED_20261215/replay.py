"""Replay the public shared-mode calculations from any working directory."""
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
    for name in ('clock', 'thermal', 'exchange', 'dense', 'verify', 'renewal', 'returntest', 'dilution', 'shell', 'paircheck'):
        subprocess.run([sys.executable, '-I', '-B', str(HERE/(name+'.py'))], check=True)
    ref = runpy.run_path(str(HERE/'shared.py'))
    alt = runpy.run_path(str(HERE/'renewal.py'))
    largest = 0.
    for f in ref['FRACTIONS']:
        for s in ref['CLEAR']:
            _, m, j = ref['run'](f, s)
            other = alt['marginal'](f, s)
            np.testing.assert_allclose([m, j], other, atol=1e-11, rtol=0)
            largest = max(largest, float(np.max(np.abs(np.array([m,j])-other))))
    print('Largest waiting-time vs direct probability difference', largest)
    with (HERE/'counts.csv').open(encoding='utf8', newline='') as stream:
        header, *stored = csv.reader(stream)
    assert header == ref['HEADER'] and len(stored) == 410
    np.testing.assert_allclose(np.array(stored, float), np.array(ref['rows'](), float),
                               atol=1e-11, rtol=2e-11)
    html = (HERE.parents[1]/'site/shared/index.html').read_text(encoding='utf8')
    embedded = html.split('<script type="application/json" id="counts">')[1].split('</script>')[0]
    assert json.loads(embedded) == stored and 'zenodo.org/records/25243579' in html
    print('Verified all 410 rows and embedded chart data')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
