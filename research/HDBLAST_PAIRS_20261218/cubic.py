"""Rational checks for cubic.md. Python 3, standard library, no input files."""
from fractions import Fraction as Q
from math import comb

DELTA, L, SHIFT = Q(1, 8), Q('9.7'), Q('.004758')
PI_LO, PI_HI = Q('3.1415'), Q('3.1416')
A = Q('4.18')
# Energy ceiling, last available benchmark, first excluded benchmark.
BRACKETS = (
    ('4.999', '.019280', '.019295'),
    ('5',     '.019624', '.019640'),
    ('5.001', '.019970', '.019985'),
)
# J, lower and upper bounds on active binding, minimum margin at 5.001,
# upper bound on geometric ratio, first site, spatial correction used.
TAILS = (
    (Q('.019985'), '1.00375618', '1.00375619', '.0000018', '.99866', 7620, SHIFT),
    (Q('.020'),    '1.00371278', '1.00371279', '.000045', '.993315', 1405, SHIFT),
    (Q('.08') / 3, '.98472360',  '.98472361',  '.014276', '.887443', 68, Q(0)),
    (Q('.08'),     '.85195623',  '.85195624',  '.147043', '.683076', 20, Q(0)),
)


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def returns(n):
    """Number of 2n-step closed walks on the simple cubic lattice."""
    total = sum((comb(n, i) * comb(n-i, k))**2
                for i in range(n+1) for k in range(n-i+1))
    if n:
        require((n+1) * total < 9**n, 'centered moment comparison')
    return comb(2*n, n) * total


WALKS = tuple(returns(n) for n in range(21))


def green(j, c):
    """Enclose G_J(c-delta) by closed walks and a geometric tail."""
    w = c - DELTA + 6*j
    r = (6*j/w)**2
    require(j > 0 and c > DELTA and r < 1, 'Green function arguments')
    g = sum(count * (j/w)**(2*n) for n, count in enumerate(WALKS)) / w
    return g, g + r**len(WALKS) / ((1-r) * w)


def enclose(j, low, high):
    require(low < high and green(j, low)[0] > low and
            green(j, high)[1] < high, f'active binding at {j}')


def constants():
    # Machin's identity and alternating arctangent series.
    x, y = Q(1, 5), Q(1, 239)
    low = x - x**3/3 + x**5/5 - x**7/7
    require(PI_LO < 16*low - 4*y, 'lower pi bound')
    require(16*(low + x**9/9) - 4*(y - y**3/3) < PI_HI, 'upper pi bound')
    q, u = Q('.3098'), Q('.0683')
    require(0 < PI_LO/2 - q*L/2 and PI_HI/2 - q*L/2 < u, 'trial phase')
    require(q * (1-u*u/2) / u > Q('4.5'), 'trial flux')
    require(20 * Q('1.006') < Q('4.5')**2, 'trial decay')
    qc, cmin = Q('.308481'), Q('1.0037')
    require(qc**2 > 20*SHIFT, 'interior frequency')
    require(20*(cmin-DELTA-SHIFT) >= A**2, 'barrier')
    require(PI_LO - qc*(L+1/A) > qc / Q('4.1'), 'lower Robin penalty')
    require(20*(Q('.05')-SHIFT) > Q('.95')**2, 'upper energy bin')
    p = Q('.65')
    require(p * (cmin-DELTA)**2 * (1+cmin**2) > 1, 'active density')
    jmin, e1, e2 = Q('.019'), Q('.005'), Q('.05')
    require(e1 > SHIFT, 'middle energy bin')
    require(PI_HI**2 * e1 < 4*jmin, 'small ball within unit radius')
    m1, m2 = Q('.0026'), Q('.28')
    require((12*e1/(11*jmin))**3 < (6*PI_LO**2*m1)**2, 'small ball mass')
    require(PI_HI**2 * (e2/(4*jmin))**3 < (6*m2)**2, 'large ball mass')
    r0, r2 = (A+Q('4.1'))/(A-Q('4.1')), (A-Q('.95'))/(A+Q('.95'))
    require(r0 == Q('103.5') and r2 < Q('.63'), 'trace ratios')
    require(Q('.63') + p*(r0*m1 + Q('.37')*m2) < Q('.88'), 'trace sum')
    # Earlier half-line contact, at equal bandwidth with the J=.020 cube.
    j = Q('.060')
    def polynomial(c):
        return c*(c-DELTA) - (1-j*c)**2
    low, high = Q('1.0038'), Q('1.006')
    require(polynomial(low) < 0 < polynomial(high), 'half-line root')
    require(j*high < 1 and 2*j < DELTA, 'half-line trial data')
    require(6-low+q**2/20 < Q('5.001'), 'half-line edge')
    print('Trial, barrier, momentum volumes and operator trace bounds passed.')
    print('Matched half-line at j=.060 has an edge below 5.001.')


def verify():
    constants()
    for e, j1, j2 in BRACKETS:
        E, jo, jc = map(Q, (e, j1, j2))
        require(0 < 6*jo < DELTA and jc >= Q('.019'), 'hopping range')
        enclose(jo, 6-E + Q('.3098')**2/20, Q('1.006'))
        enclose(jc, Q('1.0037'), 6-E + SHIFT)
        print(f'E = {e}   available 0 < J <= {j1}   excluded J >= {j2}')
    for j, lo, hi, eta, z, n, shift in TAILS:
        lower, upper, margin, ratio = map(Q, (lo, hi, eta, z))
        enclose(j, lower, upper)
        if shift:
            require(j >= Q('.019') and lower > Q('1.0037'), 'trace hypotheses')
        require(6-upper+shift-Q('5.001') > margin > 0, 'closed-channel margin')
        require(0 < ratio < 1 and ratio + 1/ratio < 2+margin, 'decay')
        require(2*ratio**(2*n) < Q(1, 10**6)*(1-ratio**2), 'tail probability')
        print(f'J = {j}   {lo} < C < {hi}   margin > {eta}   tail from {n} < 1e-6')


if __name__ == '__main__':
    verify()
