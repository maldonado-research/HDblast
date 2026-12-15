"""Check continuum arguments, energy ledgers, solver agreement and plotted data."""
import csv
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys

for key in ('OPENBLAS', 'OMP', 'MKL', 'NUMEXPR'):
    os.environ[key+'_NUM_THREADS'] = '1'

import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    for name in ('threshold', 'example', 'driven', 'bound', 'reservoir', 'autonomous', 'sequence'):
        subprocess.run([sys.executable, '-I', '-B', HERE/(name+'.py')], check=True)
    ev = runpy.run_path(str(HERE/'evolution.py'))
    independent = runpy.run_path(str(HERE/'independent.py'))
    independent['main']()
    calculated = ev['reproduce']()
    with (HERE/'release.csv').open(encoding='utf-8', newline='') as f:
        header, *rows = csv.reader(f)
    assert header == ev['HEADER'] and len(calculated) == len(rows) == 12
    site = (HERE.parents[1]/'site/unitary/index.html').read_text(encoding='utf-8')
    tag = '<script type="application/json" id="release">'
    assert site.count(tag) == 1 and 'zenodo.org/records/25241420' in site
    assert json.loads(site.split(tag)[1].split('</script>')[0]) == rows
    for measured, saved in zip(calculated, rows):
        assert measured[:3] == saved[:3]
        np.testing.assert_allclose(np.array(measured[3:], float), np.array(saved[3:], float),
                                   rtol=1e-8, atol=1e-12)
    for j, upper in enumerate([1, 2, 4]):
        split = independent['check'](224, 1024, upper)[0]
        np.testing.assert_allclose(split, np.array([r[3:] for r in rows[j*4:j*4+4]], float),
                                   rtol=1e-8, atol=1e-12)
    print('Verified all continuum checks, both evolutions and 12 chart rows.')


if __name__ == '__main__':
    main()
