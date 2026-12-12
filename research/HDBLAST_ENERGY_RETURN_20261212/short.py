"""Rational comparisons for the time-dependent local charged short wave."""
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
C = F('3.7e-6')
eps = F('2e-25')
max_x, max_y = F('2.1e-6'), F('.0045')
Amin = F('.999')
min_a, max_a = F('4.69'), F('4.71')
min_u, max_u = F('.151'), F('.156')
T = 501
dt = F(500, 452540940)


def check(test, label):
    if not test:
        raise ArithmeticError(label)


def exp_lower(x, terms):
    total = term = F(1)
    for j in range(1, terms+1):
        term *= x/j
        total += term
    return total


def inputs():
    with ZipFile(ROOT/'previous/HDBLAST_FIRST_SCREENING_20261212.zip') as arc:
        doc = json.loads(arc.read('input.json'), parse_float=lambda x: F(float(x)))
    for i in (0, 1):
        z = json.loads((ROOT/f'zero{i}.json').read_text(), parse_float=lambda x: F(float(x)))
        inc = doc['inputs'][f'{i}-16384']['incident']
        check(inc[0][0] <= z['t'] < z['t'] + dt < inc[-1][0], 'incident support')
        check(all(abs(j) < 5 for _, j in inc) and
              all(r[0] < t[0] for r, t in zip(inc, inc[1:])), 'incident amplitude')
        a, a0, u, h, phi = (z[k] for k in ('a','a0','u','H','phi'))
        rate, B = z['rate'], z['B']
        check(452540940 < rate < 452540942 and F('.286') < z['mu'] < F('.287'), 'scales')
        check(Amin < a/a0 - F('.02')*dt < a/a0 < 1 and min_a < a0*Amin < a0 < max_a, 'radii')
        check(F('1.73') < B*Amin*min_u/rate < B*max_u/rate < F('1.8'), 'pump')
        check(F('.00470') < F(10**7)/(a0*rate) < F('.00471') and
              F(3)/(a0*rate) < F('1.42e-9'), 'wave numbers')
        check(abs(z['x']) < F('2e-6') and 0 < B < 5202000000, 'main magnetic seed')
        rows = np.load(ROOT/f'birth{i}.npy', allow_pickle=False)
        total, energy = F(0), F(0)
        for A, y, c in rows:
            b = z['potential'] - F(float(A))
            w = F(float(c))
            check(w > 0 and b > 0 and 0 < F(float(y)) < F('.032'), 'cohort')
            total += w
            energy += w*(b + F('.4'))
        check(total < F('3.64e-6') and energy < F('.0025'), 'particle moments')
        check(F('.287') < F('.4') and F('.032')/3 < (F('.4')-F('.287'))**2, 'birth bound')
        f = phi/F('.0012')
        e = F('.01272')*f*f*(3-2*f) + u*u/2
        for r in (0, F('1e-25')):
            check(abs(a**4*(h*h+1/a**2-(e+r)*(2+e+r))) < 10, 'gap mass')
        check(-F('.02') < h-76*dt < h+76*dt < 0, 'H interval')
        check(min_u < u-180*dt < u+180*dt < max_u, 'pump speed interval')
        check(F('.00018') < phi < phi+max_u*dt < F('.00021'), 'scalar interval')
        print('Pulse', i, 'initial count and energy upper bound', float(total), float(energy))


def background():
    check(500/Amin < T, 'time range')
    d = F('3.14')*(F('.286')*Amin)**2/max_y
    n = F('.303')**2 / (2*F('3.14')**3) / exp_lower(d, 100)
    check(n*max_y**2 < F('1e-30') and n*max_y < F('1e-28'), 'birth rates')
    check(F('.287')**2 + max_y/3 < 1 and F('3.64e-6')+T*F('1e-30') < C, 'count')
    check(F('2e-6')+T*F('1.42e-9')*max_y < max_x, 'magnetic field')
    check(T*(F('1.8')*max_x + C + F('1e-28')) < max_y, 'electric field')
    check((max_x**2 + max_y**2)/2 < F('.000011'), 'main wave energy')
    check(F('.0025') + T*max_y*(C+F('1e-28')) < F('.0026'), 'particle energy')
    rad = eps*(F('.0026')+F('.000011'))/Amin**4
    check(rad < F('1e-25') and F('.01272')+max_u**2/2+rad < F('.03'), 'background energy')
    check(95/(1+F(180,69)**2) < 13 and 6*F('.01272')/F('.0012')/4 < 16, 'coupling bounds')
    check(eps*5202000000*max_x*max_y/Amin**4 < F('1e-18'), 'direct debit')
    flux = 25 + (5 + 13*max_u)**2
    check(130 + (169+F('.06'))*max_u + 16 + F('1e-18') < 180, 'scalar rate')
    check(1/min_a**2+22/min_a**4+F('1.03')*(3*max_u**2+4*rad)+flux < 76, 'H rate')
    check(2*max_a**4*F('1.05')*flux < 80000 and dt*80000 < 1, 'gap rate')


def growth():
    w, rho, detune = F('.091'), F('.087'), F('.00024')
    kmin, kmax = F('.0047'), F('.00471')
    check(w*w - detune < kmin*(F('1.73')-kmax) and
          kmax*(F('1.8')+kmax) < w*w+detune, 'detuning')
    L = F('3.51')
    check(L*F('.286')*Amin > 1, 'velocity derivative')
    current = C*L*(3+kmax*35)
    field = C*L*35
    check(current < F('.000042') and field < F('.00046'), 'stream response')
    check(F('2.24')**2 > 5 and
          F('2.24')*(w+kmax)+field < 3*rho and 3 < 35*rho, 'stream cone')
    err = (2*detune+F('.000042'))/(2*w)
    check(err < F('.003') and w-err > rho and
          (detune+F('.000042'))/w < rho, 'wave cone')
    check(1/exp_lower(30*(w+rho), 10)+F('.003')/(w+rho) < F('.1'), 'contracting part')
    check(F('.9')**2*w*w/(5*(w*w+kmax*kmax)) > F('.15'), 'energy ratio')
    for t, goal in ((420, F('.00004')), (450, F('.003'))):
        bound = F('.15')*F('5e-36')*exp_lower(2*rho*t, 180)
        check(bound > goal, 'energy target')
        print('Elapsed s', t, 'linear energy lower estimate', float(bound))


if __name__ == '__main__':
    inputs()
    background()
    growth()
