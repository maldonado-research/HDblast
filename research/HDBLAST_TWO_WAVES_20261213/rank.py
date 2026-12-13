"""Rational checks of the one-current test for harmonics 3 and 12."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
L_MIN, L_MAX = 452540941, 452540942
B_MIN, B_MAX = 5201000000, 5202000000
R_MIN = F('.99996')
K_MIN = 3 / (F('4.71') * L_MAX)
K_MAX = 3 / (F('4.69') * L_MIN)
SEED3 = F('9.99e-36')
SEED12 = F('1e-19')
S_END = 735996
EPS = F('2e-25')
FLOOR = F('6e-8') * B_MIN * R_MIN / L_MAX
SHIFT = F('2e-16')
U_SHIFT = F('1e-24')
I_LIMIT = F('2e-11')
Q = 10**42


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def ceil(x):
    return -(-x // 1)


def up(x):
    return F(ceil(x * Q), Q)


def sqrt_bounds(x):
    n = isqrt((x * Q * Q) // 1)
    return F(n, Q), F(n + 1, Q)


XM, XP = sqrt_bounds(SEED3)


def shell(i, data, blocks):
    # Assign the entire interval containing the latest possible time.
    table = data['inputs'][f'{i}-16384']
    check(L_MIN < data['rate'] < L_MAX and B_MIN < table['B'] < B_MAX,
          'clock and drive')
    check(S_END < L_MIN * F('.0017') and S_END/R_MIN < 740000 and
          1-F('.02')*F('.0017') > R_MIN, 'clock range')
    knots = [(F(t), F(j)) for t, j in table['incident']]
    check(knots[0][0] == 0 and knots[-1][0] > F(S_END,L_MIN), 'incident support')
    previous = n = 0
    cum = F('1e-50')
    phi = F(0)
    caps = []
    for s, u in blocks:
        check(s > previous and u >= 60000, 'drive limits')
        while knots[n][0] < F(s, L_MIN):
            a, p = knots[n]
            b, q = knots[n+1]
            check(b > a, 'ordered knots')
            cum += (b-a)*(p*p+p*q+q*q)/3
            n += 1
        emax = cum / (1 - F('.12')*F(s,L_MIN))
        cap = sqrt_bounds(2*emax)[1] * B_MAX / L_MIN
        caps.append((F(s-previous)/R_MIN, cap))
        phi += F((s-max(previous,48))*u,10**12*L_MAX)
        previous = s
    check(previous == S_END, 'time')
    v = phi/F('.0012')
    potential = F('.01272')*v*v*(3-2*v)
    available = emax - potential - F(u,10**12)**2/2
    check(emax < F('.014') and F('.0017')*sqrt_bounds(2*emax)[1] < F('.0012')
          and available < F(['.000302','.000337'][i]), 'room for energy')
    return caps, available


def startup():
    G = B_MAX*F('1.1e-7')/L_MIN
    norm = F('3.17e-18')
    check((SEED3+SEED12**2)/(1-G*48/R_MIN) < norm*norm, 'initial total')
    check(4*K_MAX*norm*48/R_MIN < F('1e-24'), 'initial magnetic change')
    check(F('1.08')**2 > 1+F('.4')**2 and
          F('1.08')*4*K_MAX*norm*48/R_MIN < U_SHIFT and
          F('1.08')*norm*48/R_MIN + 740000*U_SHIFT < SHIFT, 'initial shifts')
    check(FLOOR > 5*K_MAX, 'positive factors')


def lower(a, b, blocks, delta=I_LIMIT):
    # a,b are the endpoints of a coupling interval. Its sign is fixed.
    m = max(abs(a),abs(b))
    check(m <= F('.4') and (a >= 0 or b <= 0), 'interval')
    if b <= F('.02'):
        h = SEED12 - max(b*XP,b*XM)
        ell = 4*SEED12 - min(a*XP,a*XM)
    else:
        check(a >= F('.045'), 'orientation')
        h = a*XM-SEED12
        ell = b*XP-4*SEED12
    check(h > F('1.08e-24'), 'positive hidden projection at startup')
    c = K_MIN*(4+m*m)/(1+m*m)
    residual = (h - K_MAX*max(0,ell)/FLOOR - 3*K_MAX*m*delta
                - 4*K_MAX*SHIFT - c*740000*U_SHIFT)
    check(residual > 0, 'initial comparison')
    x, y = int(Q*residual), 0
    prev = 48
    for s, u in blocks:
        g = R_MIN*B_MIN*F(u,10**12)/L_MAX - 4*K_MAX
        dt = s-prev
        z = dt*dt*c*g
        diag = 1+z/2
        off = dt*(1+z/6)
        x,y = int(diag*x+c*off*y),int(diag*y+g*off*x)
        prev = s
    v = F(y,Q)-U_SHIFT
    check(v > 0,'electric amplitude')
    return (EPS/2)*v*v/(1+m*m)


def upper(tolerance, caps):
    # Comparison of Z'' with C+R Z. Enclose the transfer by a positive series.
    check(F('0') < SEED12/XP-tolerance and SEED12/XM+tolerance < F('.04'),
          'aligned interval')
    z, v = F(0), F(0)
    for dt, g in caps:
        h = XP*tolerance
        c = g*h + K_MAX*(3*SEED12+h)
        r = 4*K_MAX*(g+4*K_MAX)
        w = dt*dt*r
        check(0 < w < 1, 'short block')
        # cosh(sqrt(w)), sinh(sqrt(w))/sqrt(w), (cosh(sqrt(w))-1)/w
        series = []
        for m in (0,1,2):
            term = F(1,2) if m == 2 else F(1)
            total = term
            for j in range(1,9):
                term *= w/((2*j+m-1)*(2*j+m))
                total += term
            series.append(up(total+term/300))
        a, b, d = series
        z, v = up(a*z+dt*b*v+c*dt*dt*d), up(a*v+dt*b*(r*z+c))
    # The actual hidden field magnitude is at most v, since the
    # unnormalized projected amplitude equals sqrt(1+b^2) times it.
    mag = sqrt_bounds(SEED3+SEED12**2)[1]+4*K_MAX*z
    return (EPS/2)*(v*v+mag*mag)/R_MIN**4


def main():
    startup()
    data = json.loads((ROOT/'base/base/input.json').read_text())
    # Closed subintervals in units of 1/1000.
    edges = [list(range(-400,1,50))+[20],
             [45,50,60,80,100,150,200,250,300,350,400]]
    for i in (0,1):
        blocks = json.loads((ROOT/f'base/lower{i}.json').read_text())
        caps, remaining = shell(i,data,blocks)
        floor = min(lower(F(a,1000),F(b,1000),blocks)
                    for part in edges for a,b in zip(part,part[1:]))
        check(floor > F('.00038'), 'incompatible intervals')
        # The single opposing direction b=-1/sqrt(999).
        opposing = lower(-SEED12/XM,-SEED12/XP,blocks,delta=0)
        aligned = upper(F(0),caps)
        near = upper(F('.0001'),caps)
        check(opposing > F(['.0128','.0466'][i]), 'opposing direction')
        check(aligned < F('1.3e-16') and near < F('1.6e-6'), 'aligned direction')
        print(i,'remaining',float(remaining),'floor',float(floor),
              'opposing',float(opposing),'aligned',float(aligned),
              'near',float(near),flush=True)


if __name__ == '__main__':
    main()
