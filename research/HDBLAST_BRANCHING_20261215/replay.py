"""Reconstruct the exit states, solve on two grids, and test the published tables."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
POWER = HERE.parent / 'HDBLAST_SCALAR_POWER_20261214'
BATH = HERE.parent / 'HDBLAST_THERMAL_BATH_20261215'
LATE = HERE.parent / 'HDBLAST_DISCHARGE_20261215'
NU = 4/7 * 10.75 * (10.75/106.75)**(1/3)
PROFILES = [('fixed', 0), *[('exp', t) for t in (.01, .05, .10, .20, 1)],
            *[('pow', n) for n in (2, 8, 16, 64)], ('zero', 0),
            *[('charged', f) for f in (.01, .025, .05, .075, .10, .20)]]
KEYS = ('case', 'stretch', 'drag', 'q0')
FIELDS = 'V B A C H error tz tu vz vu limit exp1 exp3 exp10 completed logt charge entropy v_off'.split()


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path):
    with path.open(newline='') as f:
        return [{k: v if k in ('case', 'profile') or v == '' else float(v)
                 for k, v in row.items()} for row in csv.DictReader(f)]


def key(row):
    return (row['case'], row.get('stretch', 1), row.get('g', row.get('drag')),
            round(row.get('q_initial', row.get('q0', 1/3)), 10))


def G(t):
    return t/(1+2*t)**1.5


def incoming(r, bath, matches):
    R, beta, t = r['H_end_over_mass'], bath['beta_end'], bath['t_end']
    s, = [a for a in matches if a['n'] == 7 and a['m'] == .02
          and key(a)[:3] == key(r)[:3]]
    z0 = math.sqrt(.02544) - .02*(s['p'] - .0012*r['stretch'] - .000015)
    H0 = math.sqrt(z0**2 + s['u']**2 + 2*s['fluid'])
    Q = s['g']/(3*H0)*math.sqrt(beta*(.02*R)**2/(2*s['fluid']))
    Q *= G(t)/G(bath.get('q_initial', 1/3)**2)
    x = math.sqrt(Q*(1-2*beta)/(2*beta))
    de = 3*Q*R*((1+2*t)*x-3*t)/((1-t)*x)
    Ze = R*math.sqrt((2-beta)/3)
    require(0 < t < 1 and .01 < de < .75, (key(r), t, de))
    require(R*math.sqrt(1-beta)-Ze < 3*math.pi*Ze**2/4, 'field bound')
    require(math.isclose(NU*beta/(1-beta)/r['visible_gain'], r['delta'],
                         rel_tol=1e-10), 'normalization')
    return R, beta, t, Q, x, de


def allowed(delta, target=.10):
    return (target-delta)/(NU+target) if delta <= target else ''


def shifted(delta, b):
    return (delta+NU*b)/(1-b)


def solve(rows, tmp):
    binary = Path(tmp)/'evolve'
    subprocess.run(['g++', '-O3', '-std=c++17', '-Wall', '-Wextra', '-Werror',
                    str(HERE/'evolve.cpp'), '-o', str(binary)], check=True)
    jobs = []
    for r, (R, beta, te, Q, _, de) in rows:
        budget = r['visible_gain'] * allowed(r['delta'])
        for kind, p in PROFILES:
            for h in (.04, .02):
                jobs.append(f'{R} {beta} {de} {te} {Q} {budget} {kind} {p} {h}\n')

    def batch(lines):
        result = subprocess.run([str(binary)], input=''.join(lines), text=True,
                                capture_output=True, check=True)
        return [dict(zip(FIELDS, map(float, line.split()), strict=True))
                for line in result.stdout.splitlines()]

    with ThreadPoolExecutor(4) as pool:
        groups = pool.map(batch, [jobs[j:j+20] for j in range(0, len(jobs), 20)])
        results = [v for group in groups for v in group]
    require(len(results) == len(jobs), 'job count')
    return results


def inputs():
    delayed = read(LATE/'delayed.csv')
    late = [r for r in delayed if r['rate'] == .01]
    matches = read(POWER/'match.csv') + read(POWER/'retimed.csv')
    earlier = read(BATH/'remap.csv') + read(BATH/'variation.csv')
    bath = {key(r): r for r in earlier}
    require(len(delayed) == 135 and len(late) == len(bath) == len(earlier) == 45,
            'input count')
    return delayed, [(r, incoming(r, bath[key(r)], matches)) for r in late]


def table(name, rows, write):
    path = HERE/(name+'.csv')
    cols = list(rows[0])
    if write:
        with path.open('w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=cols, lineterminator='\n')
            writer.writeheader()
            for r in rows:
                writer.writerow({k: (f'{v:.12g}' if isinstance(v, float) else v)
                                 for k, v in r.items()})
    saved = read(path)
    for r, other in zip(rows, saved, strict=True):
        require(cols == list(other) == list(r), (name, 'columns'))
        for k, v in r.items():
            ok = v == other[k] if isinstance(v, str) else math.isclose(
                v, other[k], rel_tol=1e-7)
            require(ok, (name, key(r), k, v, other[k]))
    print(f'{path.name} verified {len(saved)} rows')


def check_constant(delayed, write):
    out = []
    for r in delayed:
        delta = r['delta']
        row = {k: r[k] for k in (*KEYS, 'rate', 'delta')}
        row.update(max_010=allowed(delta), max_020=allowed(delta, .2))
        for b in (.001, .003, .005, .010):
            row[f'delta_{int(b*1000):03}'] = shifted(delta, b)
            require((shifted(delta, b) <= .1) == (row['max_010'] != '' and
                                                  b <= row['max_010']), 'threshold')
        out.append(row)
    table('constant', out, write)
    strong = [r for r in out if r['drag'] == .3 and r['rate'] == .01]
    require([sum(r[f'delta_{m:03}'] <= .1 for r in strong) for m in (1, 3, 5, 10)]
            == [40, 40, 16, 0], 'constant branch counts')
    page = HERE.parents[1]/'site/branching/index.html'
    block = page.read_text().split('id="histories">')[1].split('</script>')[0]
    require(json.loads(block) == [[r[k] for k in ('drag', 'q0', 'rate', 'delta')]
                                 for r in delayed], 'chart source')


def remainder(s):
    # Exponential envelope starting at the cut. See handoff.md.
    d = .01
    max_drag = .75+3*s['H']
    decay = d - (max_drag-d)*d*d/(8*(1-d/2)) - 4*s['H']
    require(decay > 0, 'late envelope')
    return 1.5*(1+d/2)/(1-d/2)*s['C']/decay/(s['V']-s['B'])


def verify(rows, results, write):
    it = iter(results)
    weights, switches, charged = [], [], []
    bath = {key(b): b for b in read(BATH/'remap.csv') + read(BATH/'variation.csv')}
    err = grid = tail = therm = 0
    for r, (R, beta, te, Q, x, de) in rows:
        label = {k: r[k] for k in KEYS}
        w = beta/(1-beta)
        for kind, p in PROFILES:
            coarse, s = next(it), next(it)
            for field in FIELDS:
                if field != 'error':
                    a, b = coarse[field], s[field]
                    require(math.isclose(a, b, rel_tol=1e-6), (label, kind, field, a, b))
                    grid = max(grid, abs(a-b)/(abs(b) or 1))
            err = max(err, s['error'])
            tail = max(tail, remainder(s))
            V, B = s['V'], s['B']
            require(0 <= B < V and V > 1, (label, V, B))
            if kind == 'fixed':
                require(math.isclose(V, r['visible_gain'], rel_tol=1e-8), 'old gain')
                require(0 < s['tz'] < s['tu'] and s['limit'] > s['tz'], 'event order')
                row = dict(label, sigma_Z=s['tz'], sigma_U=s['tu'], latest=s['limit'])
                for field in ('vz', 'vu', 'exp1', 'exp3', 'exp10'):
                    row['b_'+field] = s[field]/V
                    row['delta_'+field] = shifted(NU*w/V, s[field]/V)
                weights.append(row)
                continue
            row = dict(label, profile=kind, parameter=p, Q_exit=Q, X_exit=x, d_exit=de,
                       visible=V-B, hidden_gain=B, b_eff=B/V,
                       delta=NU*(w+B)/(V-B), K=r['K_new']*math.sqrt(r['visible_gain']/(V-B)))
            if kind == 'charged':
                tf = te*math.exp(s['logt'])
                heat = (w+B)/w
                require(0 < tf < 1 and min(s['completed'], s['charge'], s['entropy']) > 0,
                        'charge and entropy')
                therm = max(therm, abs(math.log(G(tf)/G(te))+1.5*math.log(heat)-2*s['charge']),
                            abs(.75*math.log(heat*(1+2*te)/(1+2*tf))-s['entropy']))
                mass = .02*1.973269804e-16/bath[key(r)]['L_m']
                kappa = (32/1000*(2.435e18/mass)**2*beta*R**2*(1-te)**4/(1+2*te))**.25
                remaining = 1-s['v_off']/(V-B)
                require(0 < remaining < 1, 'comoving heat after the switch')
                cap = allowed(row['delta'])
                row.update(excursion_M=p*R*math.sqrt(2*(2-beta)),
                           T_duration=kappa*s['completed']/(2*math.pi),
                           visible_at_off=s['v_off'],
                           max_after_010=cap/remaining if cap != '' else '',
                           delta_after_001=shifted(row['delta'], .001*remaining),
                           sigma_off=s['completed'], t_final=tf,
                           charge_ratio=math.exp(s['charge']), entropy_ratio=math.exp(s['entropy']))
                charged.append(row)
            else:
                switches.append(row)
    require(next(it, None) is None, 'unexpected output')
    print(f'Grid {grid:.3g}, trace {err:.3g}, tail {tail:.3g}, thermal identities {therm:.3g}')
    require(err < 1e-8 and tail < 1e-11 and therm < 1e-8, 'integration checks')
    for name, data in [('weights', weights), ('switches', switches), ('charged', charged)]:
        table(name, data, write)
    page = HERE.parents[1]/'site/branching/index.html'
    block = page.read_text().split('id="charged">')[1].split('</script>')[0]
    selected = [r for r in read(HERE/'charged.csv') if r['drag'] == .30]
    fields = ('parameter', 'delta', 'visible_at_off', 'visible', 'charge_ratio')
    require(json.loads(block) == [[r[k] for k in fields] for r in selected], 'charged chart')
    for var, expected in [('delta', [40, 40, 40, 40, 38, 0]),
                          ('delta_after_001', [40, 40, 40, 38, 18, 0])]:
        got = [sum(r[var] <= .10 for r in selected if r['parameter'] == p)
               for kind, p in PROFILES if kind == 'charged']
        require(got == expected, (var, got))
    counts = [sum(r['delta_'+k] <= .10 for r in weights if r['drag'] == .30)
              for k in ('vz', 'vu', 'exp1', 'exp3', 'exp10')]
    require(counts == [40, 18, 40, 11, 0], 'weighted profiles')
    for kind, p in PROFILES[1:]:
        vals = [r['delta'] for r in switches + charged
                if r['drag'] == .3 and r['profile'] == kind and r['parameter'] == p]
        require(len(vals) == 40, 'sample size')
        print(kind, p, f'{min(vals):.8f}–{max(vals):.8f}', sum(v <= .10 for v in vals))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate numerical tables')
    write = parser.parse_args().write
    delayed, rows = inputs()
    check_constant(delayed, write)
    with tempfile.TemporaryDirectory() as tmp:
        verify(rows, solve(rows, tmp), write)
    for program in ('perturbations.py', 'yukawa.py'):
        subprocess.run([sys.executable, '-I', '-B', str(HERE/program)]
                       + (['--write'] if write else []), check=True)


if __name__ == '__main__':
    main()
