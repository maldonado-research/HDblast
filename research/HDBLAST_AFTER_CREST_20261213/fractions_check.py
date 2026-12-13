"""Exact arithmetic checks of stated bounds using the outward-rounded table."""
from fractions import Fraction as F
import csv
from pathlib import Path

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

root = Path(__file__).resolve().parent
with (root/'enclosures.csv').open() as f:
    table = list(csv.DictReader(f))
assert len(table)==60
low,high = F('.15949'),F('.15950')
assert low**2 < F('.02544') < high**2
assert 2*F('.0512035968')>F('.32001')**2
for row in table:
    def v(k):
        return F(row[k])
    name = row['test']
    if row['outcome'] == 'blocked':
        assert v('t_max') < F(dict(low='3.88',steep='3.95',split='.048',descent='7.39')[name])
        if name == 'split':
            assert row['case'].startswith('1') and v('peak_upper')<=F('.001184')
        continue
    if row['outcome'] == 'entry':
        assert v('t_max') < F('.021') and F('.00123') <= v('phi_min') <= v('phi_max') <= F('.00125')
        assert F('-.01858') <= v('H_min') <= v('H_max') <= F('-.0134')
        assert F('.014') <= v('u_min') <= v('u_max') <= F('.03')
        continue
    assert row['outcome']=='turn' and v('Hdot_min')>0 and v('u_min')>0
    dmin = low-v('m_max')*(v('phi_max')-F('.001215'))
    dmax = high-v('m_min')*(v('phi_min')-F('.001215'))
    assert v('phi_min')>F('.00123') and 0<dmin<dmax
    emin = (dmin**2+v('u_min')**2)/2 + v('rho_min')-F('2.2e-48')
    emax = (dmax**2+v('u_max')**2)/2 + v('rho_max')+F('5.7e-15')
    assert 0 < emin < emax
    fl,fr = v('rho_min')/emax,v('rho_max')/emin
    assert F('.02') < fl < fr < F('.09')
    assert v('rho_min') > 6*10**10*F('5.7e-15')
    assert F('.974') < v('alpha_min') < v('alpha_max') < F('.981')
    bounds = dict(reference=('3.757','3.775'), middle=('3.47','4.34'), split=('3.09','3.18'),
                  rate1300=('5.01','5.54'), rate1420=('4.37','4.56'),
                  rate1430=('4.33','4.51'), rate1440=('4.30','4.48'))
    t,u = map(F,bounds[name])
    assert t<v('t_min')<v('t_max')<u
    if name=='reference':
        assert F('.97765')<v('alpha_min')<v('alpha_max')<F('.97792')
        l,r=map(F,('.044','.0444') if row['case'][0]=='0' else ('.0403','.0406'))
        assert l<fl<fr<r
        print(row['case'], 'reference radiation bounds, rounded', float(fl),float(fr))
    if name=='middle':
        assert F('.026')<fl<fr<F('.070')
        assert F('.9760')<v('alpha_min')<v('alpha_max')<F('.9801')
print('Checked times, rejection checkpoints, radii and radiation bounds.')
