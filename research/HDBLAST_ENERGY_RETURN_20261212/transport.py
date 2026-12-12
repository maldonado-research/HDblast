"""Instantaneous charged pressure bounds at two first zeros. See transport.md."""
import json
from fractions import Fraction as F
from math import factorial, isclose, pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
Q = F('.303')
PI_LO = F('3.14')
M_LO, M_HI = F('.286'), F('.287')
E_MAX, FLOOR = F(1330), F('1e-8')
MOMENT_LIMITS = (F('3.96e-5'), F('6.03e-8'), F('9.41e-11'), F('.0265'))


def require(test, name):
    if not test:
        raise ArithmeticError(name)


def exp_lower(x):
    return sum(x**k / factorial(k) for k in range(101))


def ceilings():
    # Upper bounds on log(1+4p^2/FLOOR^2) and atanh(beta)/beta in the CM.
    require(exp_lower(F(53)) > 1 + (2*E_MAX/FLOOR)**2, 'elastic logarithm')
    require(1 - (M_LO/E_MAX)**2 > F('.95')**2 and
            exp_lower(F('9.5')) > 2*E_MAX/M_LO, 'annihilation logarithm')
    # Largest absolute row sum of the 6-by-6 Laguerre Jacobi matrix.
    zmax = max(2*i + 1 + i + (i+1 if i < 5 else 0) for i in range(6))
    require(1329**2 + M_HI**2 + F('.032')*zmax/(PI_LO*F('.9999')**2)
            < E_MAX**2, 'energy support')
    n, u, v, z = MOMENT_LIMITS
    factor = Q**4/(16*PI_LO*z)
    elastic = factor*F(20, 3)*((24*53 + 3)*n*u + 12*M_HI**3*u*v/FLOOR)
    annihilation = factor*15*n*u
    require(elastic + annihilation < F('1.36e-10'), 'combined rate')
    require(annihilation < F('2.3e-13'), 'annihilation rate')
    return dict(elastic=float(elastic), annihilation=float(annihilation),
                total=float(elastic + annihilation))


def moment_bounds(rows, state):
    # Binary64 inputs treated as exact. Round each weighted summand outwards
    # before summation so the running totals have a common denominator.
    a, mu, A = (F(state[key]) for key in ('alpha', 'mu', 'potential'))
    require(a > F('.9999') and M_LO < mu < M_HI, 'radius and mass')
    norm = Q**2*a**3
    scale = 10**30
    n = u = v = z = 0
    for raw in rows:
        birth, y, weight = map(F, map(float, raw))
        p = (A-birth)/a
        require(0 < p < 1329 and 0 < y < F('.032') and weight > 0, 'cohort support')
        w = weight*scale
        n -= (-w)//1
        u -= (-w)//p
        v -= (-w)//(p*p)
        mean_transverse_sq = y/(PI_LO*a*a)
        z += (w*(p-(mu**2+2*mean_transverse_sq)/(2*p)))//1
    values = [F(t, scale)/norm for t in (n, u, v, z)]
    require(all(x < limit for x, limit in zip(values[:3], MOMENT_LIMITS[:3]))
            and values[3] > MOMENT_LIMITS[3], 'one-sided moment bounds')
    return values


def pulse(index):
    state = json.loads((HERE/f'zero{index}.json').read_text())
    rows = np.load(HERE/f'birth{index}.npy', allow_pickle=False)
    require(rows.ndim == 2 and rows.shape[1] == 3 and abs(state['y']) < 1e-10,
            'first-zero snapshot')
    limits = moment_bounds(rows, state)
    # Independent floating-point reconstruction of the six-node distribution.
    # y at the zero is set to zero, only y at each birth enters the moments.
    a, mu, A = (state[key] for key in ('alpha', 'mu', 'potential'))
    birth, y, w = rows.T
    node, weight = np.polynomial.laguerre.laggauss(6)
    q2 = float(Q)**2
    count = w[:, None]*weight/(q2*a**3)
    p = (A-birth[:, None])/a
    r2 = y[:, None]*node/(pi*a*a)
    energy = np.sqrt(mu**2+p*p+r2)
    z = float((count*(p*p-r2/2)/energy).sum())
    n, u, v = (float((count/energy**i).sum()) for i in range(3))
    check = [(n*q2*a**3/2, state['pairs']),
             ((count*energy).sum()*q2*a**4, state['D']),
             (z*q2*a**4, state['PL']-state['PT'])]
    require(all(isclose(x, y, rel_tol=2e-12) for x, y in check), 'Cloud 8 conventions')
    require(u < limits[1] and v < limits[2] and z > limits[3], 'moment reconstruction')
    return dict(cohorts=len(rows), moments=[n, u, v, z],
                outward_moments=list(map(float, limits)), max_energy=float(energy.max()),
                reference_scale=sqrt(q2*u))


def calculate():
    return dict(screening_floor=float(FLOOR), bounds_per_s=ceilings(),
                first_zeros=[pulse(i) for i in range(2)])


def compare(x, y):
    if isinstance(x, dict):
        require(x.keys() == y.keys(), 'archive keys')
        for k in x:
            compare(x[k], y[k])
    elif isinstance(x, list):
        require(len(x) == len(y), 'archive length')
        for a, b in zip(x, y):
            compare(a, b)
    else:
        require(isclose(x, y, rel_tol=2e-12), 'archive value')


if __name__ == '__main__':
    result = calculate()
    compare(result, json.loads((HERE/'transport.json').read_text()))
    print(json.dumps(result['bounds_per_s'], indent=2, allow_nan=False))
