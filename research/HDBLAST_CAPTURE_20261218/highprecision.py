"""Optional independent packet check. Python 3 and mpmath, no NumPy or SciPy."""
import csv
from importlib.util import module_from_spec, spec_from_file_location
from math import comb
from pathlib import Path

import mpmath as mp


ORDER = 210
WALK_ORDER = 350


def check(statement, label):
    if not statement:
        raise ArithmeticError(label)


def watson_check():
    """Numerical cross-check of the gamma product by a Bessel integral."""
    gamma = mp.sqrt(6) * mp.fprod(mp.gamma(mp.mpf(i)/24) for i in (1, 5, 7, 11))
    gamma /= 32*mp.pi**3

    def integrand(s):
        if s == 1:
            return 2*(3/(2*mp.pi))**mp.mpf('1.5')
        u = s/(1-s)
        x = u*u/3
        return 2*u/(1-s)**2 * (mp.exp(-x)*mp.besseli(0, x))**3

    direct = mp.quad(integrand, [0, mp.mpf('.5'), mp.mpf('.8'), 1])
    check(abs(direct-gamma) < mp.mpf('1e-35'), 'Watson comparison')
    print('Watson integral and gamma product agree within 1e-35', mp.nstr(gamma, 36))
    return gamma


def walk(power):
    """Return count at the origin by a direct binomial sum."""
    if power % 2:
        return 0
    n = power//2
    return comb(2*n, n)*sum(comb(n, j)**2*comb(2*j, j) for j in range(n+1))


def odd_moments(split, walks):
    """Propagate parity amplitudes and two lattice polynomials in adjacency."""
    contacts = [[walks[i]+sign*(walks[i+1]//6) for i in range(ORDER)]
                for sign in (1, -1)]
    plus, minus = 0, 1
    p, q = [], []
    moments = [minus]
    for _ in range(ORDER):
        vp = sum(x*y for x, y in zip(p, contacts[0]))
        vq = sum(x*y for x, y in zip(q, contacts[1]))
        p = [plus] + [-192*x for x in p]
        q = [minus] + [-192*x for x in q]
        plus, minus = (-852*plus+split*minus+345600*vp,
                       -852*minus+split*plus+345600*vq)
        moments.append(minus)
    return moments


def pole(h, watson, walks):
    a, d = mp.mpf('.48'), mp.mpf('.125')
    if not h:
        z = 1/(1+d*watson/a)
        return mp.mpf(0), z, z
    coefficients = [mp.mpf(walks[2*i])/36**i for i in range(WALK_ORDER+1)]

    def diagonal(y, sign):
        x = y/a
        w = mp.polyval(coefficients[::-1], (1+x)**-2)/(1+x)
        if sign == 1:
            return d+y-d*((2+x)*w-1)
        return y+d*x*w

    def determinant(y):
        return diagonal(y, 1)*diagonal(y, -1)-h*h

    y = mp.findroot(determinant, (mp.mpf('.04'), mp.mpf('.05')))
    check(y > 0 and abs(determinant(y)) < mp.mpf('1e-40'), 'pole residual')
    ratio2 = (h/diagonal(y, -1))**2
    derivative = [mp.diff(lambda t: diagonal(t, sign), y) for sign in (1, -1)]
    z = (1+ratio2)/(derivative[0]+ratio2*derivative[1])
    return -y, z*ratio2/(1+ratio2), z


def energy_rule(integers, bound_data):
    """Use the first energy-weighted inverse root to recover Y and loss."""
    a = mp.mpf('.48')
    energy, mass, z = bound_data
    moments = [mp.mpf(x)/2400**i for i, x in enumerate(integers)]
    series = [mp.binomial(-mp.mpf('.5'), i)*(-1)**i for i in range(ORDER+1)]
    l0 = [x*y for x, y in zip(series, moments)][::-1]
    l1 = [x*y for x, y in zip(series, moments[1:])][::-1]

    def evaluate(e):
        t = e-1-a
        k = mp.sqrt(e)
        l = mp.polyval(l0, 1/t)/mp.sqrt(t)
        centered = mp.polyval(l1, 1/t)/mp.sqrt(t)
        y = t*l-centered
        transmission = 1/(1+l/k)**2
        reflection = (1-mp.sqrt(transmission))**2
        excited = 1-reflection-transmission
        bound = 2*transmission*mass/(k*mp.sqrt(e-1-energy))
        loss = 2*transmission*((1+a)*l+centered)/k
        saved = bound*(1+energy)
        return dict(L=l, Y=y, R=reflection, T=transmission, excited=excited,
                    bound=bound, free=excited-bound, donor=z*bound, loss=loss,
                    bound_energy=saved, free_energy=loss-saved)
    return evaluate


def verify(directory):
    spec = spec_from_file_location('reference_times', directory/'times.py')
    reference = module_from_spec(spec)
    spec.loader.exec_module(reference)
    with mp.workdps(50):
        print('Numerical comparison at 50 decimal digits using mpmath', mp.__version__)
        watson = watson_check()
        walks = [walk(i) for i in range(2*WALK_ORDER+1)]
        nodes, weights = mp.gauss_quadrature(24, 'legendre')
        center = mp.mpf('2.25')
        predictions = {}
        for split in (0, 3):
            h = mp.mpf(split)/2400
            moments = odd_moments(split, walks)
            check(reference.L == 2400 and moments[:181] == reference.moments(split)[1][:181],
                  'integer odd moments')
            atom = pole(h, watson, walks)
            print('h', mp.nstr(h, 5), '181 integer moments matched, pole energy, mass, donor weight',
                  *(mp.nstr(x, 22) for x in atom))
            evaluate = energy_rule(moments, atom)
            values = [evaluate(center+x/100) for x in nodes]
            for key, value in evaluate(center).items():
                predictions['center', h, key] = value
                predictions['packet', h, key] = mp.fsum(
                    w*row[key] for w, row in zip(weights, values))/2
        check(len(predictions) == 44, 'number of independent predictions')
        with (directory/'capture.csv').open(newline='') as handle:
            for row in csv.DictReader(handle):
                key = row['beam'], mp.mpf(row['h']), row['quantity']
                check(key in predictions, f'unexpected or repeated row {key}')
                value = predictions.pop(key)
                check(mp.mpf(row['lower']) <= value <= mp.mpf(row['upper']),
                      f'{key} gave {mp.nstr(value, 25)} outside the stored interval')
        check(not predictions, 'missing capture rows')
        print('All 44 numerical values are inside the stored intervals.')


if __name__ == '__main__':
    verify(Path(__file__).resolve().parent)
