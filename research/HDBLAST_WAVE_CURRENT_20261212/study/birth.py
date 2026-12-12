"""Arithmetic and endpoint checks for the conditional rest-energy test in birth.md."""
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def inequalities():
    # Decimal model inputs are exact here. The upper bound on pi suffices.
    L = Q('50e-6') / Q('1.973269804e-16')
    scale2 = 6 * (Q('2.435e18') / L)**2
    q, m, pi_hi = Q('.303'), Q('.000511'), Q('3.141593')
    lo, hi, T, S = map(Q, ('4.69', '4.71', '.011', '.002346'))
    seed, hit = Q('1e-60'), Q('1e-25')
    n, numax = 3, 400000
    require(T / lo < S, 'conformal duration')
    require(lo * L * q**2 * m / (2*pi_hi**3) > 899040, 'conductivity scale')
    # At the first wave threshold, all earlier electric amplitudes are bounded.
    x, d, s = Q('.0071'), Q('.99989'), Q('.2572')
    require(seed < 2 * hit * Q('1e-17')**2 and
            (hi/lo)**2 * (Q('1e-17') + n*S) < x, 'magnetic amplitude')
    require(1-2*x*x > d and
            (pi_hi*m*m)**2 < s*s*q*q*scale2*2*hit*d, 'local exponent')
    require(sum((-s)**j/factorial(j) for j in range(6)) > Q('.7732')
            and 899040*d*Q('.7732') > 695000, 'first crossing cost')
    require(2*numax*S*(hi/lo)**4*hit < Q('1.91e-22'), 'reservoir before crossing')
    # Alternative test if the reservoir can pay for pairs produced later.
    pool, y2, d, s = Q('1e-20'), Q('5.15e-21'), Q('.99995'), Q('.036')
    require(lo**4*pool > numax*S*y2 and
            (1-n*n*S*S-d)*y2 > 2*hi**4*seed, 'time averaged field')
    require((pi_hi*m*m*hi**2)**2 < s*s*q*q*scale2*d*y2 and
            899040*d*(1-s) > 866000, 'cumulative cost')


def endpoints(raw):
    rates = (160,200,220,240,250,260,270,280,290,300,310,320,340,360,400)
    report = {}
    for steps in (4096,8192,16384):
        selected = rates if steps < 16384 else (290,320)
        waves, pools, times, outcomes = [], [], [], []
        for rate in selected:
            for pulse in (0,1):
                path = raw / f'drain-{rate}-60-{pulse}-{steps}.json'
                row = json.loads(path.read_text())
                stop = row['stop']
                wave, pool = stop['spectrum']
                require(row['name']=='drain' and row['n']==steps and row['mix']==pulse
                        and row['nu']==rate*1000 and row['seed']==1e-60 and
                        row['K']==1000 and row['phase']=='both', path.name)
                require(0 < stop['t'] < .011 and 0 < stop['eta'] < .002346
                        and 4.69 < stop['a'] < 4.71 and row['pulse']['max_H'] < 0,
                        f'{path.name} endpoint geometry')
                require(wave > 2.54e-20 and pool > 1.48e-18 and row['target'] > 7.5e-8,
                        f'{path.name} density comparisons')
                waves.append(wave)
                pools.append(pool)
                times.append(stop['t'])
                outcomes.append(row['arrival'])
        require(outcomes.count('reverse') == (10 if steps < 16384 else 0)
                and outcomes.count('cut') == (20 if steps < 16384 else 4),
                'arrival outcomes')
        report[steps] = dict(cases=len(waves), wave_min=min(waves), pool_min=min(pools),
                             latest=max(times), cut=outcomes.count('cut'),
                             reverse=outcomes.count('reverse'))
    return report


def verify(raw=None):
    inequalities()
    raw = Path(raw) if raw is not None else Path(__file__).resolve().parent.parent/'raw'
    return endpoints(raw)


if __name__ == '__main__':
    print(json.dumps(verify(), indent=2, allow_nan=False))
