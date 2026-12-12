"""Exact rational checks for rise.md. Use python -I -B rise.py."""
from fractions import Fraction as Q
from math import factorial, isqrt


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


PI_LO, PI_HI = Q('3.14'), Q(22, 7)
QED = Q('.303')
C_LO, C_HI = (QED**2 / (2 * p**2) for p in (PI_HI, PI_LO))
AM, AP = Q('.99996'), Q('1.00004')
MM, MP = Q('.904'), Q('.906')
K, U = Q(230000), Q('.8')
S, H = Q('.0016'), Q('.02')
DM, MT = Q('1.27e-10'), Q('3e-5')
RATIO, MLOSS = Q('1.003'), Q('2.3')
BETA, FARADAY = Q('5.84'), Q('4.5e-9')
EPS = Q('1e-7')
X_SEED, X_LIMIT = Q('1e-8'), Q('.00039')
BASE_LOSS, LINEAR_LOSS = Q('.005'), Q('3e-6')
V_MIN, V_JOIN, V_END = Q('.34'), Q('.85'), Q('.9999')
ROWS = [
    # lower field, central half-width, proposed impulse ceiling
    (Q('.34'), Q(11), Q(46000)),
    (Q('.37'), Q(10), Q(24000)),
    (Q('.42'), Q(9), Q(10000)),
    (Q('.5'), Q(7), Q(3500)),
    (Q('.65'), Q(6), Q(1000)),
]


def lower_exp_minus(x):
    return sum((-x)**n / factorial(n) for n in range(22))


def ceil_root(q):
    scale = 10**6
    z = isqrt(q.numerator * scale**2 // q.denominator)
    x = Q(z + 1, scale)
    need(x**2 > q, "rounded root")
    return x


def floor_q(q, scale=10**9):
    return Q((scale * q.numerator) // q.denominator, scale)


def scales():
    m4, L = Q('2.435e18'), Q('50e-6') / Q('1.973269804e-16')
    omega4 = QED**2 * 6 * (m4 / L)**2 * Q('2e-27')
    lam_lo, lam_hi = Q('1.431e8'), Q('1.432e8')
    need(lam_lo**4 < omega4 * L**4 < lam_hi**4, "clock")
    # exp(-z) >= 1-z and exp(z) <= 1/(1-z) for 0 <= z < 1.
    need(AM < 1 - H*S and 1/(1-H*S) < AP, "radius")
    need(V_END < AM**2, "physical field threshold")
    need(S * lam_hi / AM < K-1, "longitudinal coverage")
    mass4 = Q('.000511')**4 / omega4
    need(MM**4 < mass4*AM**4 and mass4*AP**4 < MP**4, "mass range")
    need(MP*H*AP / lam_lo < DM and MP*H*S < MT, "mass variation")
    need(3 / (Q('4.69')*lam_lo) < FARADAY, "Faraday coefficient")
    need((Q('5.202e9')*Q('.75') + 3) / (Q('4.69')*lam_lo) < BETA, "scalar pump")
    need(Q('3.16e-17')**2 < Q('1e-60') / Q('1e-27')
         < Q('3.17e-17')**2 < X_SEED**2, "magnetic seed")
    need(C_HI < Q('.00466'), "spin measure")
    need((Q('1e-7') + 500*DM)/MM < 2*EPS, "short preparation")
    need(Q('3.17e-17') + FARADAY*Q('1e-7') < X_SEED, "magnetic drift")
    need(U**2 + MP**2 < Q('1.21')**2, "transverse ceiling")


def errors():
    need(MP/MM < RATIO, "gap ratio")
    need(Q(1, 2) + Q(11, 8)/MM**2 < MLOSS, "mass term")
    need((2 + RATIO * PI_HI/4)/4 < Q('.70'), "arbitrary tail")
    need(MLOSS * MT < Q('.00008'), "central tail mass loss")
    need(DM*(11**2/V_MIN**2 + 1/V_MIN) + EPS + EPS**2 < Q('.0000012'), "central mass and joins")
    z0, z1 = Q('.366'), Q('.367')
    need((1 + 2*z0)**2 < 3 < (1 + 2*z1)**2, "phase maximum point")
    need((1-z0**3)**2 < Q('1.03')**2*(1-z1**2), "phase ratio")
    # asinh((K+1)/.904) < log(2(K+1)/.904+1) < 14
    need(sum(Q(14)**j / factorial(j) for j in range(24)) > 2*(K+1)/MM + 1, "log")
    pre = 2*RATIO*(Q('1.01') * Q('.70')**2 * RATIO**2 * 2/(3*MM**2)
                   + 101*(MLOSS*MT)**2 * 14)
    pre = Q('1.1')*pre + 11*EPS**2*((K+1)**2+2*Q('1.21')*(K+1))
    post = 2*RATIO*Q('.70')*RATIO*PI_HI/2
    weight = C_HI * U**2/2
    need(weight*(pre+post) < BASE_LOSS, "prior return")
    post_linear = 2*K*(2*RATIO*MLOSS+2)*DM/V_MIN
    # Integral of |alpha'| <= (AP^2 H / lambda_lo) D/v_min.
    trace_linear = 2*K*2*MP*AP**2*H/Q('1.431e8')/V_MIN
    need(weight*(post_linear + trace_linear) < LINEAR_LOSS, "return and trace work")


def support(v0, v1, R, sample):
    """Return rational G,J for the bound G D(D-2R)-J D on final crossing energy."""
    need(V_MIN <= v0 < v1 <= 1 and 0 < R <= 11 and sample > 2*R, "support domain")
    G = J = Q(0)
    for j in range(1, 65):
        r = ceil_root(MP**2 + Q(j,100))
        g = PI_HI*r**2/(2*v0)
        lz = floor_q(lower_exp_minus(g))
        a = (lz - 2*r*v1/R**3 - r**2*v1/(8*R**4)
             - Q('.00008')/R - Q('.0000012'))
        b = Q('1.03') * 2*r*R**2/3 * (1/v0 - 1/v1)
        h = max(0, floor_q(a - b/(sample-2*R)))
        G += (2*h*a - h*h) * C_LO / 200
        J += (2*h*b) * C_LO / 200
    need(G > 0 and J >= 0, "positive coefficients")
    return G, J


def certify():
    scales()
    errors()
    # Bound the impulse from s_z to the first v=.85.
    start = ROWS[0][0]
    impulse = start * K
    for (v0, R, d), upper in zip(ROWS, [x[0] for x in ROWS[1:]]+[V_JOIN]):
        G, J = support(v0, V_JOIN, R, d)
        gain = G*d*(d-2*R) - J*d
        pump = BETA*(X_SEED + FARADAY*(v0*(K - d/V_JOIN) + d/2))*d
        cost = pump + BASE_LOSS + LINEAR_LOSS*d
        need(G > BETA*FARADAY*(Q(1, 2)-v0/V_JOIN) and gain > cost,
             "preliminary impulse exclusion")
        impulse += start*(1/v0 - 1/upper)*d
        print(f"v = {float(v0):.2f} to .85: D < {d}")
    need(impulse < 86523 and X_SEED + FARADAY*86523 < X_LIMIT, "magnetic field")
    R = Q('4.75')
    G, J = support(V_JOIN, Q(1), R, Q(90))
    A = G - BETA*FARADAY/2
    B = 2*R*G + J + BETA*X_LIMIT + LINEAR_LOSS
    C = (V_END**2 - V_JOIN**2)/2 - BASE_LOSS
    need(A > 0 and 4*A*C > B**2, "exclusion of final climb")
    need(C - B**2/(4*A) > Q('.005'), "strict work deficit")
    print("Impulse to .85 < 86523, |x| at .85 < .00039, work deficit > .005.")
    # An independent incoming-state comparison on the shorter segment only.
    G, J = support(V_JOIN, Q(1), Q(8), Q(1600))
    d = Q(1600)
    available = 2*9 + (BETA*(Q('.00015') + FARADAY*d/2) + LINEAR_LOSS)*d
    need((G*d*(d-16)-J*d)/3 > available, "all-state impulse")
    need(AP*d/V_JOIN < 1883 and (V_END - V_JOIN)*V_JOIN/(AP*d) > Q('7.96e-5'),
         "all-state slope")
    G, J = support(V_JOIN, Q(1), Q(5), Q(100))
    A = G/3 - BETA*FARADAY/2
    B = (10*G+J)/3 + BETA*Q('.00015') + LINEAR_LOSS
    need(A > 0 and (V_END**2 - V_JOIN**2)/2 - B**2/(4*A) > 2*Q('.042'),
         "all-state starting charge energy")
    print("Arbitrary incoming state: D < 1600, duration < 1883, initial matter > .042.")
    print("All rational checks passed.")


if __name__ == '__main__':
    certify()
