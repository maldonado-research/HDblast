"""Check the clock, scalar readout, return work and outcome margins exactly."""
import csv
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise SystemExit("Leave assertions on.")
here = Path(__file__).resolve().parent


def read(name):
    with (here/name).open() as fp:
        return list(csv.DictReader(fp))


events = read('events.csv')
snaps = read('snapshots.csv')
assert len(events) == 48 and len(snaps) == 240
key = lambda q: (q['case'], q['test'], q['channel'])
states = {(key(q), F(q['s'])): q for q in snaps}
assert len(states) == len(snaps)
assert len({key(r) for r in events}) == len(events)
tolerance = F('.006')
wave_budget = (F('1e-6')+F('4e-9'))/4
assert wave_budget == F('2.51e-7')
bounds = {'fixed':('-.01123','-.00823'), 'free':('.02539','.03584'),
          'long':('.00782','.01248')}
for e in events:
    end = e['channel']
    s0,s1,s2,s3,s4 = [states[key(e),F(t)] for t in ('.25','2','2.25','2.5','3.25')]
    assert F(e['s_min']) > F('3.25') and F(e['slope_integral_max']) < F('.26')
    assert F(s0['phi_min']) > F('.00446')
    assert F(s0['E_min']) > 7*F(s0['phi_max'])**2
    assert F(s1['E_max']) < F('.71')*F(s1['phi_min'])**2
    assert 2*F(e['z_min'])*F(s0['phi_min'])-wave_budget > F('.0088')
    lo,hi = map(F,bounds[end])
    assert lo < F(s4['u_min']) < F(s4['u_max']) < hi
    if end=='fixed':
        assert hi+tolerance < 0
        assert F(s2['E_min'])-F(s1['E_max']) > F('.000037')
        assert F(s3['u_max']) < 0
        assert F(e['E_max']) < F('.73')*F(s2['E_min'])
        if e['test']=='point80':
            assert F(e['E_max']) < F('.34')*F(s2['E_min'])
    elif end=='free':
        assert lo-tolerance > F('.019')
        assert F(s1['E_min'])-F(s2['E_max']) > F('.000027')
    else:
        assert lo-tolerance > 0 and hi+tolerance < F('.019')
    if end=='long':
        assert F(e['s_max'])<10 and not e['echo_min']
    else:
        assert F('1.9788') < F(e['echo_min']) < F(e['echo_max']) < F('1.9795')
    steep = F(e['m_min']) > F('.06')
    if e['outcome']=='turn':
        if end=='fixed':
            a,b = ('4.32','4.65') if steep else ('3.54','3.57')
            assert F(e['u_max'])<0
        else:
            assert not steep and end=='long'
            a,b = '3.72','3.76'
        assert F(a)<F(e['t_min'])<F(e['t_max'])<F(b)
        assert F('.9736')<F(e['alpha_min'])<F(e['alpha_max'])<F('.9784')
        assert F(e['Hdot_min'])>0
    else:
        assert e['outcome']=='blocked'
        if end=='free':
            assert F(e['t_max']) < F('4.95' if steep else '8.48')
        else:
            assert steep and end=='long' and F(e['t_max']) < F('8.25')
print('Checked 48 outcomes, energy transfers and scalar readouts from the rounded tables.')
