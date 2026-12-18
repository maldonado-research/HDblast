"""Prove the rounded conditional Maxwell bounds using exact decimal inputs."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import factorial
from pathlib import Path
import sys

def read(p):
    return json.loads(p.read_text(), parse_float=Q)

def require(ok, label):
    if not ok:
        raise ArithmeticError(label)

def sources(folder, subset):
    raw = folder / 'holdout.json'
    plateau = folder / 'plateau.json'
    for path, digest in [
        (raw, 'b8072ee1afc14088caa31ccdc81861c26a68f881e29cf1b4c99471788f717ca6'),
        (plateau, 'f09843dda666ed0f581dc897049abe46e89c6c4ea358bfc0be185719066f489f')
    ]:
        require(sha256(path.read_bytes()).hexdigest() == digest, path.name)
    require(read(plateau)['plateau_potential'] == Q('.111'), 'potential')
    require(read(plateau)['flat_field_interval']==[Q('.03000000000006'), Q('.36')], 'plateau')
    keys = 'a mu chi_energy pi sheet K X B H rho pressure phi'.split()
    data = {r['label']: {k: r['final'][k] for k in keys}
            for r in read(raw)['rows'] if r['status'] == 'upper_radius_limit'}
    require(data == subset, 'archived checkpoint subset')

def algebra():
    count = 0
    for a, h, y, z, j, s in product((2, 6), (Q(1, 5), Q(4, 5)), (0, 2),
                                     (0, 3), (Q(-2, 3), 0, Q(1, 2)), (0, 1)):
        A, c, C = Q('1.125'), Q('1.55'), 1 + Q(1, a*a)
        sigma = A + Q(y, a**4)
        sf = A + Q(z, a**4)
        mu = a**4 * (h*h + C - sigma*sigma)
        mf = Q(8)
        D, D0 = mu + 2*c*y, mf + 2*c*z
        free = sf**2 - C + mf/a**4
        require(h*h-(sigma-c)**2 == (D-D0)/a**4+free-(sf-c)**2, 'square')
        p = abs(j)-Q(1, 4)
        mudot = -4*a**4*(sigma*j+h*p)
        dy = a**4*(2*j-h*s)
        require(mudot+2*c*dy == -4*a**4*(h*p+(sigma-c)*j)-2*c*a**4*h*s, 'mass')
        count += 1
    print('Exact algebraic states', count)

def main():
    algebra()
    rows = read(Path(__file__).with_name('starts.json'))
    require(len(rows) == 4, 'four expanding starts')
    if len(sys.argv) > 1:
        sources(Path(sys.argv[1]), rows)
    v, coupling, amin, hmin = Q('.111'), Q('.04'), 120, Q('.4839')
    c, beta = 1+v+hmin, Q('.244')
    Q0, M0, M, slope = map(Q, ('.16832', '.08118', '.188', '.0222'))
    require((1+v)**2-1-Q(1,amin**2)>hmin**2, 'expansion floor')
    require(8/coupling/(amin*hmin)**2 <= beta**2 < c, 'Faraday constant')
    require(M>M0 and (M-M0)**2 >= beta**2*(Q0+M*M/c), 'uniform magnetic flux')
    require(M*M/c < slope < 4*Q0, 'decreasing common envelope')
    for label, t in sorted(rows.items()):
        a, mass, dust, kinetic = t['a'], t['mu'], t['chi_energy'], t['pi']**2/2
        R = t['sheet'] + kinetic
        require(a>=amin and mass>=0 and dust>=0 and t['H']>0, 'starting branch')
        require(t['K']==coupling and abs(t['sheet']-coupling*(t['X']**2+t['B']**2)/2)<Q('1e-25'), 'sheet')
        excursion = abs(t['pi'])/(3*hmin)
        require(Q('.03000000000006')<t['phi']-excursion and
                t['phi']+excursion<Q('.36'), 'free scalar stays on plateau')
        sigma = 1+v+dust+R
        require(abs(t['rho']+1-sigma)<Q('1e-14') and
                abs(t['pressure']+v-kinetic-t['sheet']/3)<Q('1e-14'), 'split')
        require(abs(t['H']**2-sigma**2+1+a**-2-mass/a**4)<Q('1e-12'), 'constraint')
        q, m = a**4*R+mass/(2*c), a*a*abs(t['B'])
        require(0<=q<Q0 and m<M0, 'input bounds')
        print(label, 'Q, M0', float(q), float(m))
    for n, ceiling in enumerate(map(Q, ('7.313e-9','1.517e-10','3.101e-12'))):
        exp_lower = sum(Q((4*n)**i, factorial(i)) for i in range(41))
        ratio = (Q0+n*slope)/(amin**4*v*exp_lower)
        require(ratio<ceiling, 'upward rounding')
        print('N', n, 'R / V below', float(ceiling))

if __name__ == '__main__':
    main()
