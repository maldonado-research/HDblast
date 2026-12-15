"""Best uniform fit to a one-loop Yukawa force on selected field intervals."""
import argparse
import csv
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'HDBLAST_BRANCHING_20261215' / 'yukawa.csv'
G, N, M = .01, 30, 2.435e18
S = math.log(4) / 3
C = math.exp(S - 1)
GAP = (C - S) / 2


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def calculate(row):
    m = float(row['mass_GeV'])
    ratio = float(row['initial_mass_ratio_1'])
    h = math.sqrt(8 * math.pi * G / N)
    phi = ratio * m / (2 * math.sqrt(8 * math.pi * G))
    m5 = (M * M * m / .02) ** (1/3)
    f = .01 * phi
    bound = GAP * N * h**4 * (f/m)**2 / (4 * math.pi**2)
    require(math.isclose(bound, GAP * 1e-4 * G * ratio**2 / (2*math.pi*N),
                         rel_tol=1e-13), 'normalization')
    require(math.isclose(ratio**2, float(row['N_threshold']),
                         rel_tol=2e-10), 'opening threshold')
    ad = math.sqrt(1.5) * m / (h * phi * .02**2)
    return {k: row[k] for k in ('case', 'stretch', 'drag', 'q0')} | dict(
        mass_GeV=m, phi_exit_GeV=phi, M5_GeV=m5, residual_pre=40000*bound,
        residual_01=bound, residual_04=16*bound, tolerance_01=.01/bound,
        g_limit_01=G*math.sqrt(.01/bound), mass_over_M5_04=4*h*f/m5,
        adiabatic_bound_04=ad)


def run(write=False):
    def err(x):
        return S*(x-1) - GAP - x*math.log(x)
    for x, sign in [(.25, -1), (C, 1), (1., -1)]:
        require(abs(err(x) - sign*GAP) < 1e-14, 'alternation')
    require(max(abs(err(.25 + .75*i/4096)) for i in range(4097)) < GAP + 1e-14,
            'error on mesh')
    with SOURCE.open() as src:
        rows = [calculate(r) for r in csv.DictReader(src)]
    strong = [r for r in rows if float(r['drag']) == .3]
    require(len(rows) == 45 and len(strong) == 40, 'histories')
    require(all(631 < r['residual_01'] < 666 and r['adiabatic_bound_04'] < .024
                for r in strong), 'strong drag')
    require(all(r['mass_over_M5_04'] < .091 for r in rows), 'bulk comparison')
    path = HERE / 'radiative.csv'
    if write:
        with path.open('w', newline='') as dst:
            writer = csv.DictWriter(dst, fieldnames=list(rows[0]), lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    with path.open() as src:
        for a, b in zip(csv.DictReader(src), rows, strict=True):
            require(list(a) == list(b), 'columns')
            for k, val in b.items():
                require(a[k] == val if isinstance(val, str) else
                        math.isclose(float(a[k]), val, rel_tol=1e-10), k)
    print('Verified radiative force comparison', len(rows))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write', action='store_true')
    run(parser.parse_args().write)
