"""Additional inequalities for logshell.md. Also run the underlying shell and cost checks."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
from zipfile import ZipFile
import json


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def inputs():
    with ZipFile(Path(__file__).resolve().parent.parent / 'HDBLAST_PAIR_SOURCE_20261213' / 'previous' / 'inputs.zip') as archive:
        raw = archive.read('base/input.json')
    check(sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac',
          'input checksum')
    return json.loads(raw)


def costs(seed, eps, alpha):
    """Modified comparison at the base radius in each geometric test."""
    loss = F('4e-9')
    check((1+25*10**9/F('.28'))*F('1e-28') < loss**2, 'initial occupation error')
    rows = [(25*10**6, 5200000, 280, 4530000, 4130000, '8.3e-19'),
            (10**6, 100000, F('11.2'), 8350, 6600, '1.33e-21'),
            (4*10**9, 0, 80000, 134*10**9, 118*10**9, '2.37e-14')]
    for R, J, coeff, cost, ceiling, bound in rows:
        work = seed + F('1.98')*(2*F('3.17e-18')*(R+J)
                                  + F('5.65e-9')*(R**2+F(J**2, 4))/2)
        K = 4*R if J else 25*10**9
        check(coeff >= F('1e-4')*F('.028')*K, 'mass work')
        check(ceiling > work and (ceiling-work)**2 > coeff**2*ceiling, 'adjusted budget')
        check(cost-ceiling > loss**2 and
              (cost-ceiling-loss**2)**2 > 4*ceiling*loss**2, 'adjusted cost')
        check(eps*ceiling/alpha**4 < F(bound), 'density')
        check(F(bound)*F(25*10**9, K)**2 < F('2e-13'), 'bootstrap')


def main(data):
    t, H, speed = map(F, ['.002', '.03', '.168'])
    lo, hi = 452540941, 452540942
    pi0, pi1, q = map(F, ['3.141', '3.142', '.303'])
    mu0, mu1 = F('.28611'), F('.28612')
    eps0, eps1 = F('1.999e-25'), F('2.001e-25')
    check(mu0 < F(data['mu']) < mu1 and lo < F(data['rate']) < hi, 'mass and time')
    check(eps0 < F(data['epsilon']) < eps1, 'energy scale')
    e = sum(F(1, factorial(i)) for i in range(9))
    check(F('2.718') < e and e + F(10, 9*factorial(9)) < F('2.72'), 'Euler')
    check(F('2.72')**15 < 4*10**6 < 25*10**9 < F('2.718')**24, 'logarithm')
    z0, z1 = F('.023'), F('.04')
    check(z0 < q**2 * 15/(6*pi1**2) and q**2 * 24/(6*pi0**2) < z1, 'Z range')
    a0, a1 = F('1e-45'), F('2.4e-45')
    check(a0 < F(3, 4)*eps0*z0*mu0**2/hi**2, 'shift lower')
    check(F(3, 4)*eps1*z1*mu1**2/lo**2 < a1, 'shift upper')
    shift = F('2.2e-48')
    check(a1*H**2 < shift and F('1.042')*(1-z1) > 1, 'density shift')
    check(eps1 * F('5.01e-36') < F('2e-60'), 'seed')
    seed = F('2e-28')
    check(F('5.01e-36')+F('1e-28') < seed and eps1*seed < F('5e-53'), 'enlarged seed')
    check(a1 * F('.000046')**2 < F('5.1e-54'), 'initial lower bound')
    check(a0 * F('.000045')**2 - F('2e-60') > F('2e-54'), 'negative start')
    check(3 * F('5.1e-54') * F('4.71')**4 < F('1e-50'), 'constraint shift')
    residual = F('1e-17')
    check(len(data['inputs']) == 4, 'incident histories')
    for schedule in data['inputs'].values():
        a, h0, phi0, u0 = map(F, schedule['first_state'][:4])
        check(tuple(schedule['incident'][0]) == (0, 0), 'vanishing incident flux at contact')
        check(F('4.699') < a < F('4.71') and phi0 == u0 == 0, 'contact')
        check(F('-.000046') < h0 < F('-.000045'), 'initial H')
        gap = h0**2 + 1/a**2 - F(schedule['crossings']['contact']['mass'])/a**4
        check(abs(gap)+3*F('5e-53') < residual, 'gap residual')
        check(max(abs(F(j)) for _, j in schedule['incident']) < 5, 'incident peak')

    # Close the positive auxiliary energy and the signed shell terms.
    alpha, cap, E, trace = map(F, ['.9999', '2e-13', '.0132', '2e-10'])
    check(1-H*t > alpha and F('4.699')*alpha > F('4.69') and hi*t/alpha < 906000,
          'radius and conformal duration')
    check((8*10**8)**2*eps1*cap < (trace*alpha)**2, 'positive-energy trace estimate')
    check((F('5e-53')+F('.01313')+H*t*trace)/(1-6*H*t) < E, 'energy')
    check(2*E < speed**2 and speed*t < F('.0004'), 'scalar')
    check(2*E*5201360000**2 < (F('1.87')*lo)**2, 'drive')
    check(3*H*speed + 5201360000*cap/F('.97') < F('.02'), 'scalar acceleration')
    check(F('.97')**2 < 1-z1 and H*speed < F('.006'), 'field factor')
    upp = -1/F('4.71')**2 + 2*E*(2+E) + 2*residual + (1+E)*trace
    low = 1/F('4.69')**2 + 2*H**2 + 4*shift + 2*residual + (1+E)*(6*E+trace)
    check(upp < F('.009') and F('.009')*t < F('.000045'), 'contraction')
    check(F('.000046') + t*low + 2*E < H, 'H lower bound')
    check(95**10*100 < 151**10 and low + 25 + (5 + 151*speed)**2 < 1000,
          'instantaneous H derivative')
    check(mu1*H/lo < F('1.9e-11'), 'mass derivative')
    check(mu1*(1000+2*H**2)/lo**2 < F('1.4e-15'), 'mass second derivative')
    check(F('1.5')*z1*mu1*F('1.4e-15') < F('2.5e-17'), 'mass subtraction')
    check(2*a1*(1000+2*H**2) < F('5e-42'), 'trace subtraction')
    check(mu0*alpha > F('.28'), 'initial mass')
    costs(seed, eps1, alpha)
    print('Checked logarithmic terms, initial states, gap, shell and geometric budgets.')


if __name__ == '__main__':
    main(inputs())
