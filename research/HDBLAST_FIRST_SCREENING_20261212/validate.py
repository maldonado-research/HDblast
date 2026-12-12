"""An independent potential-space integral solver for the fixed-coefficient control."""
from math import exp, pi, sqrt, factorial
from fractions import Fraction as Qr
from pathlib import Path
import json

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import erfcx

Q = .303
L = 50e-6 / 1.973269804e-16
OMEGA = sqrt(Q * sqrt(6)*2.435e18/L * sqrt(2e-25))
MU = .000511 / OMEGA
RATE = L * OMEGA
C = Q**2 / (2*pi**2)
K = pi*MU**2
G = .5
CURL = 3 / (4.7*RATE)
X0 = sqrt(1e-35)
SAMPLES = (400, 600, 800, 900, 1000, 1100, 1180, 1200, 1300,
           1400, 1500, 1600, 1800, 2000, 2200, 2300, 2350, 2370)
RUNS = [(1., True), (.5, True), (.25, True), (.125, True), (.125, False), (.0625, True)]
ROOT = Path(__file__).resolve().parent


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def lower_exp(x):
    """Round down (1-x/2^k)^(2^k) by repeated integer squaring."""
    scale, k = 10**40, 40
    base = 1-x/2**k
    check(0 < base < 1, 'exponential argument')
    a = base.numerator*scale//base.denominator
    for _ in range(k):
        a = a*a//scale
    return a


def certify():
    q, m = Qr('.303'), Qr('.000511')
    L = Qr('50e-6')/Qr('1.973269804e-16')
    omega4 = q*q*6*(Qr('2.435e18')/L)**2*Qr('2e-25')
    mu_lo, mu_hi = Qr('.286118907'), Qr('.286118908')
    check(mu_lo**4*omega4 < m**4 < mu_hi**4*omega4, 'mass')
    check(L**4*omega4 > 452540941**4, 'time unit')
    lam_hi = 3/(2*Qr('4.7')*452540941)
    pi_lo, pi_hi = Qr('3.14159265358'), Qr('3.14159265359')
    ceiling = Qr('.0281768')
    x_lo = pi_lo*mu_lo**2 / ceiling
    p_hi = Qr('4.6e-9')
    exp_lo = sum(x_lo**i/factorial(i) for i in range(24))
    check(q*q*ceiling/(2*pi_lo**3*exp_lo) < p_hi, 'source ceiling')
    r = Qr('.303')
    check(mu_hi**2+ceiling/pi_lo < r*r, 'transverse mass')
    check(r*2**24 > 3_000_000, 'lag coverage')
    delta_hi = 13*r*r*p_hi
    rhs = lam_hi*(ceiling**2/2+delta_hi)+Qr('1e-35')/8
    n = 4096
    step = ceiling/(2*n)
    a = pi_hi*mu_hi**2/step
    total = sum(j*j*lower_exp(a/j) for j in range(1,2*n,2))
    lhs = q*q*step**3*total/(pi_hi**3*10**40)
    check(lhs > Qr('2.79962e-13') > Qr('2.79960e-13') > rhs, 'fixed-drive peak ceiling')
    print('Verified positive-field upper bound',float(ceiling))

def kernels():
    """Verify both closed-form transverse averages against direct integration."""
    for y in [.0001, .008, .03, .2]:
        for d in [0., .3, 10., 1000.]:
            r = np.hypot(d, MU)
            z = erfcx(sqrt(pi/y)*r)
            for power, exact in [(1, r+sqrt(y)*z/2), (-1, pi*z/sqrt(y))]:
                def moment(u):
                    return exp(-u)*(r*r+y*u/pi)**(.5*power)
                value = quad(moment, 0, np.inf, epsabs=1e-14, epsrel=1e-12)[0]
                check(abs(value/exact-1) < 2e-12, 'moment identity')


def solve(h, correction=True):
    nmax = int(3000/h)+1
    p = np.zeros(nmax)
    ph = np.zeros(nmax)
    root = np.zeros(nmax)
    axis = h*np.arange(nmax)
    length = np.hypot(axis, MU)
    excess = MU*MU/(length+axis)
    delta = np.zeros(nmax)
    fields = []
    rows = []
    first = 1
    peak = None
    for i in range(1, nmax):
        A = axis[i]
        drive = G*(X0+CURL*A)
        work = G*(X0*A+CURL*A*A/2)
        # Earlier crossings in reverse order with lags h, 2h, ...
        z = slice(i-1, first-1, -1)
        d = slice(1, i-first+1)
        X = erfcx(length[d]*root[z])
        tail = ph[z]@X
        past = h*(p[z]@length[d]+tail)
        current = h*((p[z]*root[z]*X)@axis[d])*sqrt(pi)
        density = work-past
        # Complete the trapezoid and optional Euler-Maclaurin correction.
        for _ in range(5):
            check(density > 0., 'reached zero before minimum')
            old = density
            y = sqrt(2*density)
            root[i] = sqrt(pi/y)
            p[i] = (C/pi)*y*exp(-K/y)
            ph[i] = p[i]*sqrt(y)/2
            m = erfcx(MU*root[i])
            inv_mean = sqrt(pi)*root[i]*m
            L0 = MU+sqrt(y)*m/2
            birth = p[i]*L0
            J = current
            coefficient = 0.
            if correction:
                J += h*h*p[i]*inv_mean/12
                dL = (L0-MU*MU*inv_mean)/(2*y)
                derivative = p[i]*((1+K/y)*L0/y+dL)
                coefficient = derivative*(drive-J-birth)/y
            density = work-past-h*birth/2+h*h*coefficient/12
        if p[i] == 0. and first == i:
            first = i+1
        check(abs(old-density) < 1e-17, 'implicit endpoint')
        delta[i] = h*(p[z]@excess[d]+tail+birth/2)-h*h*(coefficient+correction*p[i])/12
        fields.append(density)
        check(density > 0., 'field crosses zero before its minimum')
        if A in SAMPLES:
            rows.append(dict(A=float(A), y=y, J=J, birth=birth, matter=work-density, work=work))
        if i < 5:
            continue
        f = fields[-5:]
        if f[1] < f[2] > f[3]:
            check(peak is None, 'duplicate peak')
            interp = Polynomial.fit(np.arange(-2, 3, dtype=float), f, 4)
            offset = brentq(interp.deriv(), -1, 1)
            peak = A+h*(offset-2), sqrt(2*interp(offset))
        if not (f[1] > f[2] < f[3]):
            continue
        # Refine the minimum from the current equation. The source is
        # exponentially small here and underflows throughout this bracket.
        check(peak is not None and np.max(p[i-4:i+1]) == 0., 'minimum bracket')
        def balance(a):
            dist = a-axis[:i-4]
            t = root[:i-4]
            x = erfcx(np.hypot(dist, MU)*t)
            return G*(X0+CURL*a)-h*sqrt(pi)*((p[:i-4]*t*x)@dist)
        at_min = brentq(balance, A-4*h, A)
        dist = at_min-axis[:i-4]
        r = np.hypot(dist, MU)
        X = erfcx(r*root[:i-4])
        de = h*(p[:i-4]@(MU**2/(r+dist))+ph[:i-4]@X)
        dm = G*(X0+CURL*at_min)-h*np.sum(p[:i+1])
        we = G*(X0*at_min+CURL*at_min*at_min/2)
        y_min = sqrt(2*(we-h*(p[:i-4]@dist)-de))
        cost = np.sum(np.diff(delta[:i+1])*(p[:i]+p[1:i+1])*.5)
        lam = G*CURL
        remainder = cost-lam*(de+y_min*y_min/2)+.5*(dm*dm-(G*X0)**2)
        check(cost > lam*de > 0., 'memory comparison')
        check(len(rows) == len(SAMPLES), 'incomplete history')
        return dict(step=h, correction=correction, peak_A=peak[0], peak_y=peak[1],
                    min_A=at_min, min_y=y_min, I=cost, delta_min=de, delta_prime_min=dm,
                    relative_identity_residual=abs(remainder/cost), rows=rows)
    raise ArithmeticError('end not reached')


def verify():
    certify()
    kernels()
    reference = json.loads((ROOT/'validate.json').read_text())
    runs = []
    for (h, correction), saved in zip(RUNS, reference, strict=True):
        row = solve(h, correction)
        check(row.keys() == saved.keys(), 'data fields')
        for field in ['step', 'correction', 'peak_A', 'peak_y', 'min_A', 'min_y',
                      'I', 'delta_min', 'delta_prime_min']:
            np.testing.assert_allclose(row[field], saved[field], rtol=2e-6, atol=1e-28)
        check(row['relative_identity_residual'] < 1e-5, 'memory identity')
        for actual, expected in zip(row['rows'], saved['rows'], strict=True):
            check(actual.keys() == expected.keys(), 'sample fields')
            for field in actual:
                np.testing.assert_allclose(actual[field], expected[field], rtol=1e-7, atol=1e-18)
        runs.append(row)
        print(h, correction, row['peak_A'], row['peak_y'], row['min_A'], row['min_y'], flush=True)
    fine, previous = runs[-1], runs[-3]
    check(abs(fine['peak_A']-previous['peak_A']) < 1e-7, 'peak location')
    check(abs(fine['peak_y']-previous['peak_y']) < 1e-12, 'peak field')
    check(abs(fine['min_A']-previous['min_A']) < 1e-7, 'minimum location')
    check(abs(fine['min_y']-previous['min_y']) < 2e-11, 'minimum field')
    check(fine['relative_identity_residual'] < 1e-7, 'refined identity')
    print('Verified six potential-space runs and 32 transverse integrals.')


if __name__ == '__main__':
    verify()
