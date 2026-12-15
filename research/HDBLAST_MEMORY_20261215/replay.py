"""Recheck proofs, sparse means, the archived table and every chart value."""
import csv
import io
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'


def run(file, *args, capture=False):
    print('Checking', file, *args, flush=True)
    return subprocess.run([sys.executable, '-I', '-B', str(HERE/file), *args],
                          cwd=HERE, check=True, text=True,
                          stdout=subprocess.PIPE if capture else None).stdout


def compare():
    page = (HERE.parents[1]/'site/memory/index.html').read_text()
    assert 'https://zenodo.org/records/25251113' in page
    embedded, = re.findall(r'<script type="application/json" id="curves">(.*?)</script>',
                           page, flags=re.S)
    chart = json.loads(embedded)
    computed = json.loads(run('curves.py', capture=True))
    assert set(chart) == set(computed) == {'16', '64', '400'}
    for n in chart:
        assert set(chart[n]) == set(computed[n]) == {'aligned', 'fresh'}
        for rule, rows in chart[n].items():
            assert len(rows) == 641
            for a, b in zip(rows, computed[n][rule], strict=True):
                assert len(a) == 4
                assert all(abs(x-y) < 1.1e-10 for x, y in zip(a, b, strict=True))

    archived = csv.reader((HERE/'comparison.csv').read_text().splitlines())
    actual = csv.reader(io.StringIO(run('independent.py', '--csv', capture=True)))
    assert next(archived) == next(actual)
    sparse = {}
    for row, ref in zip(actual, archived, strict=True):
        assert len(row) == 9 and row[:4] == ref[:4]
        vals = list(map(float, row[4:]))
        assert all(math.isclose(x, float(y), abs_tol=1e-10, rel_tol=0.)
                   for x, y in zip(vals, ref[4:], strict=True))
        n, model, on, t = row[:4]
        rule = {'aligned': 'aligned', 'scrambled': 'fresh'}[model]
        sparse[n, rule, on, float(t)] = vals
    assert len(sparse) == 1032
    for n in chart:
        for rule in chart[n]:
            for k in range(65):
                off, on = [sparse[n, rule, s, k/8] for s in ('0', '1')]
                assert all(abs((on[j]-off[j])-chart[n][rule][10*k][j]) < 1.1e-10
                           for j in range(4))
    print('Verified 15,384 chart values, 1,032 table rows and 1,560 shared values.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for script in ('crossing.py', 'tail.py', 'stationary.py', 'relaxation.py',
                   'coherent.py', 'independent.py'):
        run(script)
    compare()
    print('Reservoir memory checks passed.')
