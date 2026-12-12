"""Exact rational matrix bounds, then checks on binary-valued numerical states."""
from fractions import Fraction as Q
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def certify():
    # D (A^T P+P A+(4H)P+delta I) D, D33=1/(2 sqrt(lambda)).
    # Entries are affine separately in H, port squared and t=1/lambda.
    m, c, delta = Q(1,20), Q(1,25), Q(1,1000)
    rows = []
    for h in (0,Q(1,5000)):
        for b in (0,Q(1,10**16)):
            q11 = -2*m*c+4*h*Q(9,5)+delta
            q12 = (h-b)*c
            q22 = 2*m*c-2*h-2*b+delta
            rows.append([[q11,q12],[q12,q22-2]])  # instantaneous damping
            for t in (0,1):
                q13 = (m-2*h)*c*t/2
                q23 = (1+(h+b-m)*t)*c/2
                q33 = (-2+(2*c+delta)*t)/4
                rows.append([[q11,q12,q13],[q12,q22-2*c,q23],[q13,q23,q33]])
    slack = min(-v[i]-sum(abs(x) for j,x in enumerate(v) if i!=j)
                for matrix in rows for i,v in enumerate(matrix))
    require(slack>Q(55,100000),'Insufficient diagonal dominance')
    # b^2 <= 95^2 (3e6)^(-.8) (69/3e6)^4, using (3e6)^.8 > 1e5.
    require(3000000**4>100000**5 and 95**2*Q(69,3000000)**4/100000<Q(1,10**16),'port')
    # Analytic estimates for the late bootstrap.
    w = Q(31,10**6)
    ratio = Q(188,92)*w
    integrated = 2*Q(188,100)*w/delta
    e = Q(15,10**9)
    dark = Q(2,10**25)/Q(135,10**10) + 2*(1+e)*integrated*Q(1,10**16)
    require(dark<Q(4,10**17) and e*(2+e+dark)<Q(1,5000)**2,'exterior mass')
    require(ratio<Q(64,10**6) and (1+ratio)*(1+e/2)+dark/2 < Q(100007,100000),'H^2 upper')
    require(w+2*Q(1,5000)*integrated<Q(78,10**6),'additional radiation')
    # Lower Taylor sum for exp(2*(68.36-57.3)).
    term = total = Q(1)
    for k in range(1,61):
        term *= Q(2212,100*k)
        total += term
    require(2*Q(135,10**10)*total>100,'curvature')
    return str(slack)


def check(row):
    z = row['events']['late']
    rate = row['rate']
    r,e = Q(z['r']),Q(z['density'])
    require(rate is None or rate>=1,'rate')
    require(Q(z['loga'])>=Q(6836,100) and Q(z['phi'])>3 and 0<Q(z['H'])<Q(1,5000),'geometry')
    require(Q(135,10**10)<r<=e<Q(15,10**9) and e-r<=Q(31,10**6)*r,'material')
    require(0<Q(z['m'])<=Q(2,10**25),'bulk term')


if __name__ == '__main__':
    print('Minimum exact slack',certify())
    for name,row in json.loads((HERE/'results.json').read_text()).items():
        if 'late' in row.get('events',{}):
            check(row)
            print(name,'meets the late input bounds')
