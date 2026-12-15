"""Verify the checked-in and embedded rate table by both numerical routes."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'
import csv
import io
from fractions import Fraction
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('Enable assertions')
root = Path(__file__).resolve().parents[2]
src = root/'research/HDBLAST_LATTICE_20261215'
q = run_path(str(src/'bounds.py'))
v = run_path(str(src/'independent.py'))
noise = v['kick_generator']()
out = []
for i in range(101):
    row = [format(i/100, '.2f')]
    for s4 in [3, 1]:
        a = list(q['values'](s4, i))
        x = Fraction(a[10], q['DIVISOR'])
        text = format(float(x), '.10f')
        assert abs(Fraction(text)-x)+2*q['TAYLOR'] < Fraction(1,10**10)
        off, on = [v['fractions'](v['unitary_generator'](s4/4, k)+i/100*noise) for k in [0,1]]
        assert max(abs((on-off) - [num/q['DIVISOR'] for num in a])) < 1e-11
        row.append(text)
    out.append(row)
with io.StringIO() as f:
    writer = csv.writer(f, lineterminator='\n')
    writer.writerow(['r','g_A_T9.7','g_B_T9.7'])
    writer.writerows(out)
    table = f.getvalue()
assert table == Path(__file__).with_name('rates.csv').read_text()
page = (root/'site/lattice/index.html').read_text()
assert page.count('<script type="text/plain" id="raw">'+table+'</script>') == 1
assert page.count('id="raw"') == 1
print('Verified all 202 printed values and 4242 comparisons.')
