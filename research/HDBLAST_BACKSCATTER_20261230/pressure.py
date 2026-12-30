"""Finite local and integrated checks for a mandatory radial component."""
from pathlib import Path
import csv
from math import sqrt, pi, fsum
import sys

HERE = Path(__file__).resolve().parent
GRIDS = dict(pilot=320, mesh=640, fine=1280)
RUNS = {g+'_'+d: n for g, n in GRIDS.items() for d in ('disabled', 'centered', 'offset')}
A = 3*pi/16  # diffuse intensity, crossing-energy mean in four spatial dimensions
CUTS = (50, 66, 80, 100, 490)
INTERVALS = ((0, 516), (50, 70), (480, 500))  # thousandths of emitter age
KEYS = 'all_cap all_lam early_cap early_lam late_cap late_lam'
COLS = 'u tau net C R normalstress j inc2 ret2'


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, names, rows):
    with path.open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(names.split())
        for row in rows:
            out.writerow([format(x, '.15g') if isinstance(x, float) else x for x in row])


def local(L, E, P, j):
    """Receiver moments include C² R³. Check assumptions specific to these inputs."""
    assert E >= P > abs(j) and 0 < L < P and L > j
    cap = (E*P-j*j)/(E+P-2*j)
    # The residual beam realizes the remaining three moments at the cap.
    residual = E-cap
    v = (j-cap)/residual
    assert -1.0000000001 <= v < 0 and abs(cap+residual*v*v-P) < 1e-11
    g, b = L-j, P-L
    gap = max(0., g*g/b-b)
    assert abs((E-L)*b-g*g - (E+P-2*j)*(cap-L)) < 2e-14*E**2
    assert (E-P < gap) == (L > cap)
    # Independent relative errors. Lower L, increase E, P and shift j toward +infinity.
    e = 0.
    if L > cap:
        lo, hi = 0., 1.
        for _ in range(48):
            r = (lo+hi)/2
            l, p, h, f = (1-r)*L, (1+r)*P, (1+r)*E, j+r*abs(j)
            if (h-l)*(p-l) < max(l-f, 0.)**2:
                lo = r
            else:
                hi = r
        e = hi
        l, p, h, f = (1-e)*L, (1+e)*P, (1+e)*E, j+e*abs(j)
        assert f < l and abs(l-(h*p-f*f)/(h+p-2*f)) < 5e-14*E
    lam = max(0., (A*g-b)/((1+A)*L+P+A*abs(j)))
    return b/g, E-P, gap, 1-cap/L, e, lam


def moments(d):
    u, t, L, C, R, P, j, inc, ret = (float(d[k]) for k in COLS.split())
    assert C > 0 and R > 0 and abs((inc-ret)/4-j) < 1e-13
    if not u:
        assert t == L == P == j == inc == ret == 0
        return (u, t, 0., 0., 0., 0.), None
    E = (inc+ret)/2-P
    scale = C*C*R**3
    limits = local(L, scale*E, scale*P, scale*j)
    cap = (E*P-j*j)/(E+P-2*j)
    assert abs(cap-(inc-(E-P)**2/ret)/4) < 1e-13
    lam = (P+A*j)/(1+A)
    return (u, t, sqrt(L), sqrt(R**3*cap), sqrt(R**3*lam), sqrt(R**3*(P+j)/2)), limits


def summary(data, per_ms):
    assert len(data) == 516*per_ms+1
    rows, stats = zip(*(moments(d) for d in data))
    assert all(abs(row[0]-i/(1000*per_ms)) < 1e-13 for i, row in enumerate(rows))
    assert all(a[1] < b[1] for a, b in zip(rows, rows[1:]))
    ratios = []
    for start, end in INTERVALS:
        segment = rows[start*per_ms:end*per_ms+1]
        def integral(column, time):
            return .5*fsum((a[column]+b[column])*(b[time]-a[time])
                           for a, b in zip(segment, segment[1:]))
        X = integral(2, 0)
        ratios.extend(integral(i, 1)/X for i in (3, 4))
        if start == 0:
            radial = integral(5, 1)/X
    return ratios, radial, {i: stats[i*per_ms] for i in CUTS}


def rebuild(src, dest):
    targets, results = [], []
    dest.mkdir(exist_ok=True, parents=True)
    for run, cells in RUNS.items():
        data = read(src/(run+'.csv'))
        step = cells//40
        for d in data:
            d['net'] = float(d['s0'])**3*float(d['J'])
            assert abs(d['net']-float(d['L'])+float(d['back'])) < 1e-12
        ratios, radial, _ = summary(data, step)
        results.append([run, len(data), *ratios, radial])
        for d in data[::step]:
            targets.append([run, *(float(d[k]) for k in COLS.split())])
    save(dest/'targets.csv', 'run '+COLS, targets)
    save(dest/'pressure.csv', 'run samples '+KEYS+' radial', results)


def check(folder):
    data = read(folder/'targets.csv')
    results = {d['run']:d for d in read(folder/'pressure.csv')}
    waves = {d['run']:d for d in read(HERE/'waves.csv')}
    assert results.keys() == waves.keys() == RUNS.keys() and len(data) == 517*9
    err = [0.]*6
    print('run age_x1000 speed_ceiling wave_gap gap_floor missing_fraction tol_E tol_Lambert')
    for run, cells in RUNS.items():
        records = [d for d in data if d['run'] == run]
        ratios, radial, cuts = summary(records, 1)
        d = results[run]
        assert int(d['samples']) == int(waves[run]['nodes']) == 1+516*(cells//40)
        assert abs(float(d['radial'])-float(waves[run]['ratio'])) < 1e-12
        assert abs(radial-float(d['radial'])) < .00002
        for j, k in enumerate(KEYS.split()):
            err[j] = max(err[j], abs(ratios[j]-float(d[k])))
        assert ratios[0] < .982 and ratios[1] > 1 and ratios[3] < .991 and ratios[4] < .956
        for ms, values in cuts.items():
            print(run, ms, *(format(v, '.9g') for v in values))
        assert cuts[50][4] > .033 and cuts[50][5] > .0049
        assert cuts[66][0] < .373 and cuts[66][4] > .025 and cuts[66][5] > .014
        assert cuts[80][4] > .008 and cuts[80][5] == 0
        assert cuts[100][4] == cuts[100][5] == 0
        assert cuts[490][3] > .092 and cuts[490][4] > .048
    print('Peak quadrature changes', *err)
    assert max(err) < .000012


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    if len(sys.argv) == 1:
        check(HERE)
    elif len(sys.argv) == 3:
        src, dest = map(Path, sys.argv[1:])
        rebuild(src, dest)
        check(dest)
    else:
        raise SystemExit('python3 -IB pressure.py [RAW_DIRECTORY OUTPUT_DIRECTORY]')
