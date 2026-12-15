"""Run the study and compare the chart to its independently checked table."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1',
               OMP_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
    for name in ('count', 'count_check', 'collisions', 'routing', 'pooled',
                 'entropy', 'spectrum', 'volterra_check', 'enclosure', 'audit',
                 'pauli', 'pauli_check', 'statistics_bound', 'statistics_check'):
        print('Checking', name, flush=True)
        subprocess.run([sys.executable, '-I', '-B', name+'.py'], check=True,
                       cwd=HERE, env=env)
    site = HERE.parents[1]/'site'/'kinetics'/'index.html'
    html = site.read_text(encoding='utf-8')
    tag = '<script type="application/json" id="kinetics">'
    assert html.count(tag) == 1
    data = json.loads(html.split(tag)[1].split('</script>')[0])
    with (HERE/'kinetics.csv').open(encoding='utf-8', newline='') as f:
        header, *rows = csv.reader(f)
    assert len(rows) == 581 and all(len(row) == len(header) for row in rows)
    assert data == rows
    print('All study checks passed, including every chart row.')


if __name__ == '__main__':
    main()
