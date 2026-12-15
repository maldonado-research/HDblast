"""Replay the spatial, packet, phase, energy, absorber and web checks."""
import csv
from fractions import Fraction as F
import json
import os
from pathlib import Path
import re
from runpy import run_path

if not __debug__:
    raise RuntimeError('Enable assertions')
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np

ROOT = Path(__file__).resolve().parent
packet = run_path(str(ROOT/'packet.py'))
states = run_path(str(ROOT/'states.py'))
settings = packet['SETTINGS']
configs = [(80, 42, .81, 12), (88, 46, .53, 16), (98, 52, .68, 24)]


def margins():
    # Rational upper bounds for sqrt(257) and pi, lower bound for sqrt(2).
    assert 1604**2 > 257*100**2 and 1414**2 < 2*1000**2
    edge, low, high = F(49, 8), F(498, 100), F(502, 100)
    assert edge - (1+F(1604, 100))/16 > high
    trial = F(22, 7)**2/(20*F(97, 10)**2)-F(1414, 1000)-F(1, 16)
    assert trial < -F(147, 100) and low-trial > edge
    assert high + F(13, 4) < F(81, 8)
    assert edge-high-F(1, 4) == F(855, 1000)


def spatial(slab, key):
    bounds = states['certify'](*settings[key])
    independent = states['states'](*settings[key])
    modes = sorted(zip(slab.beta, slab.parity, *slab.expect, strict=True))
    count = [sum(hi < cut for _, hi, _ in bounds)
             for cut in (-F(1145, 1000), -F(9, 8), -F(1105, 1000))]
    assert count == {'A-off': [13, 13, 13], 'A-on': [14, 14, 14],
                     'B-off': [16, 17, 17], 'B-on': [20, 20, 21]}[key]
    for (lo, hi, p), row, other in zip(bounds, modes, independent, strict=True):
        assert row[1] == p == other[1] and lo < row[0] < hi and lo < other[0] < hi
    distance = np.max(abs(np.array(modes)-np.array(independent)))
    assert distance < 1e-9
    print(key, 'open', count, 'max spatial difference %.3g' % distance,
          'openings', [round(float(e), 10) for e in slab.openings], flush=True)
    return len(bounds)


def replay(key):
    grids = [packet['evaluate'](key, *cfg) for cfg in configs]
    slab, out, pairs = grids[-1]
    assert len(pairs) == {'A-off': 1, 'A-on': 1, 'B-off': 5, 'B-on': 6}[key]
    assert all(b > .010 and b < .04 for b in pairs[:, 0])
    n = spatial(slab, key)
    for k, (trial, rows, osc) in enumerate(grids):
        err = max(np.max(abs(rows[name]-vals)) for name, vals in out.items())
        freq = np.max(abs(osc[:, 0]-pairs[:, 0]))
        amp = np.max(abs(osc[:, 1:]-pairs[:, 1:]))
        print(' grid', configs[k], 'balance %.3g, means %.3g, gaps %.3g, beats %.3g'
              % (max(trial.errors), err, freq, amp), flush=True)
        assert max(trial.errors) < 5e-9 and err < 1e-8
        assert freq < 1e-9 and amp < 2e-13
    iso = np.hypot(pairs[:, 3], pairs[:, 4]).sum()
    assert iso < 1.5e-6
    if key == 'B-on':
        assert iso > 1.4e-6 and np.hypot(pairs[:, 3], pairs[:, 4]).max() > 8.9e-7
    for name, row in out.items():
        r, f, p, tf, nf, t, occ, v, h = row
        assert abs(r+f+p-1) < 1e-9
        assert abs(tf+t+v+h-(nf+occ)/8-5) < 1e-9
        assert tf > 5 and t > 0 and 0 < occ < 2*p
        assert 6.125*p < h < 10.125*p and v < -.855*p
        d = packet['WINDOWS'].get(name, 0.)
        assert abs((h+t+v-occ/8)/p-5) < d+1e-9
    return n, out, pairs


def compare(results):
    for mode in ('A', 'B'):
        off, on = (results[mode+'-'+x][0] for x in ('off', 'on'))
        for name, row in off.items():
            other = on[name]
            assert other[2] < row[2] and other[8] < row[8]
            assert other[8]/other[2] > row[8]/row[2]
            assert (other[4]+other[6] > row[4]+row[6]) == (mode == 'A')
    cap = run_path(str(ROOT/'cross.py'))['main']()
    err = 0.
    for key, params in settings.items():
        _, _, p, tf, nf, t, n, v, h = results[key][0]['stationary']
        calc = dict(P_tail=p, T_free=tf, N_free=nf, h_tail=h, D_tail=t-n/8+v)
        assert set(calc) == set(cap[params])
        err = max(err, max(abs(q-cap[params][k]) for k, q in calc.items()))
    print('Largest discrepancy against the independent absorber %.3g' % err)
    assert err < 5e-8


def data(results):
    page = (ROOT.parent.parent/'site/partition/index.html').read_text()
    for name in ('ledger', 'beats'):
        with (ROOT/(name+'.csv')).open() as src:
            rows = [{k: v if k in ('setting', 'packet') else float(v)
                     for k, v in row.items()} for row in csv.DictReader(src)]
        saved = json.loads(re.search(r'<script type="application/json" id="'+name+
                                     r'">(.*?)</script>', page, re.S).group(1))
        assert saved == [r for r in rows if r.get('packet') != 'stationary']
        reference = []
        for key, (out, pairs) in results.items():
            if name == 'ledger':
                for window, values in out.items():
                    reference.append(dict(setting=key, packet=window,
                                          **dict(zip(packet['COLUMNS'], values, strict=True))))
            else:
                labels = ['gap', 'T_re', 'T_im', 'N_re', 'N_im', 'V_re', 'V_im']
                for values in pairs:
                    reference.append(dict(setting=key, **dict(zip(labels, values, strict=True))))
        for row, ref in zip(rows, reference, strict=True):
            assert row.keys() == ref.keys()
            for k, v in ref.items():
                if isinstance(v, str):
                    assert row[k] == v
                else:
                    tol = 2e-13 if name == 'beats' and k != 'gap' else 1e-9
                    assert abs(row[k]-v) < tol, (k, row[k], v)


if __name__ == '__main__':
    margins()
    results = {}
    total = 0
    for key in settings:
        n, rows, pairs = replay(key)
        total += n
        results[key] = rows, pairs
    assert total == 66
    compare(results)
    data(results)
    print('Checked 66 spatial states, 12 budgets, 13 pairs and both web tables.')
