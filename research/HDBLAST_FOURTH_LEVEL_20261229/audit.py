"""Fast standard-library audit of reported numbers from the local CSVs.

This checks stored results and selected identities. It does not rerun dynamics.
"""
import csv
import sys
from itertools import product
from math import isclose, isfinite, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUTS = [(f'B10b{b}_{tag}', stage) for tag in ('three', 'adapt', 'large', 'full')
          for b, stage in ((0, 'pulse'), (1, 'pulse'), (1, 'ground'))]
TIMES = (.15, .20, .30)
AREAS = (.001, .005, .015, .030)


def table(name, *axes, launches=True):
    """Require the complete Cartesian grid, unique keys and finite numbers."""
    columns = (['run', 'stage'] if launches else []) + [a for a, _ in axes]
    expected = {state + key for state in (INPUTS if launches else [()])
                for key in product(*(values for _, values in axes))}
    data = {}
    with (HERE / (name + '.csv')).open(newline='') as f:
        for row in csv.DictReader(f):
            for key, value in row.items():
                if key not in ('run', 'stage'):
                    row[key] = float(value)
                    assert isfinite(row[key]), (name, key, value)
            index = tuple(row[k] for k in columns)
            assert index in expected and index not in data, (name, index)
            data[index] = row
    assert data.keys() == expected, (name, expected - data.keys())
    return data


def close(x, y):
    assert isclose(x, y, rel_tol=1.e-9, abs_tol=1.e-10), (x, y)


def timing():
    odd = table('odd', ('T', TIMES), ('delay', (0, .04, .15)))
    sine = table('odd_filter', ('T', (.20,)), ('delay', (0,)))
    for r in odd.values():
        close(r['coefficient'], sum(r['v'+c] for c in ('1234','2224','2334','2444')))
        assert r['dmin'] > 361 and r['joint'] > 1.079*r['energy']
        assert r['energy'] > 1.115*r['high']
    for key, r in table('odd_timing').items():
        offset = key[0].startswith('B10b1') and key[1] == 'pulse'
        assert r['onset_dmin'] > 134 and r['center_dmax'] < -64
        assert r['onset_short'] < r['vac_short'] and r['long'] > r['vac_long']
        assert (r['vacuum_cross_T'] < .192 if offset else r['vacuum_cross_T'] > .238)
        assert (r['vacuum_cross_d'] < .023 if offset else r['vacuum_cross_d'] > .048)
        for case in (odd[key+(.20,0)], odd[key+(.15,.04)], sine[key+(.20,0)]):
            assert (case['coefficient']-case['vacuum'])*(1 if offset else -1) > 0
    print('Timing verified for', len(odd), 'polynomial and', len(sine), 'sine cases')


def filter_audit():
    periods = ('T', (*TIMES, .35))
    floor = table('filter_floor')
    assert min(r['speed_position_norm_min'] for r in floor.values()) > .00342
    for (run, stage, t), r in table('filter_recoil', periods).items():
        close(r['W1'], 40*r['q1'])
        close(r['residual2'], 20*(r['q1']**2+r['speed1']**2))
        if t == .20:
            offset = run.startswith('B10b1') and stage == 'pulse'
            assert r['W1'] < 0 if offset else r['W1'] > 0
    vac = table('filter_vacuum', periods, launches=False)
    for r in vac.values():
        for k in ('P1', 'W1', 'W4', 'M3_W1', 'M4_W1', 'M4_W4'):
            assert 0 < r[k+'_lo'] <= r[k+'_hi'] < r[k+'_lo']+.001
    v = vac[.20,]
    ratio = v['W1_lo']/v['M4_W1_hi']
    assert ratio > 2100 and v['W4_lo'] > 3885342
    print(f'Filter recoil and vacuum intervals verified, T=0.20 tower/four ratio > {int(ratio)}')


def clock():
    levels = (3,4,5,6,7,8,9,10,12,16)
    data = table('clock', ('M', levels), ('T', TIMES), ('area', AREAS[1:]))
    for r in data.values():
        close(r['credit']-r['draw'], r['margin'])
        assert 0 <= r['distance_all'] <= r['distance_now'] <= 1
    passed = [sum(r['margin']>0 for r in data.values() if r['M']==m) for m in levels]
    assert passed[:6] == [108,108,108,108,104,84] and passed[-1] == 0
    for m, minimum in ((4,.03174),(5,.01909),(6,.00796)):
        sample = [r for r in data.values() if r['M']==m and r['area']==.005]
        assert min(r['distance_all'] for r in sample) > minimum
    print('Clock verified for', len(data), 'cases. Positive margins by level', dict(zip(levels,passed)))


def pair():
    axes = (('cut',(20,24,26)), ('T',TIMES), ('area',AREAS))
    errors = table('four_error', *axes, launches=False)
    data = table('pair', *axes)
    assert len(data)==432
    cap = 16/729
    for r in data.values():
        assert 0 <= r['low'] <= r['lo0'] <= r['p0'] <= r['hi0'] <= r['high'] <= 1
    for area in AREAS:
        group = [r for r in data.values() if r['cut']==26 and r['area']==area]
        count = sum(r['low'] > cap for r in group)
        assert len(group)==36 and count==(36 if area<=.005 else 0)
        if area<=.005:
            # Recheck even using the universal density-matrix norm bound of one.
            for r in group:
                e = errors[26,r['T'],area]
                delta = e['leakage']+e['defect']
                assert sqrt(r['min_grid']-r['rem']) > sqrt(cap)+delta
        print(f"K=26 area {area:.3f} above 16/729 in {count}/36, minimum {min(r['low'] for r in group):.8f}")
    e = errors[26,.20,.005]
    assert e['dim']==3063 and 0 < e['odd_from_pair'] <= e['fourth_from_pair'] <= 1
    delta = e['leakage'] + e['defect']
    lower = max(0.,sqrt(e['odd_from_pair'])-delta)**2
    assert lower > .00144
    print(f'All {len(data)} pair rows present. Pure-pair odd probability lower bound {lower:.8f}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    sys.path.insert(0,str(HERE))
    from uniform import run
    run(HERE)
    timing()
    filter_audit()
    clock()
    pair()
