"""Rational margins for spectral.md. No quadrature or input files."""
from fractions import Fraction as F


def need(statement):
    if not statement:
        raise ArithmeticError('spectral bound')


def exp_box(x):
    term = total = F(1)
    for i in range(1, 50):
        term *= x/i
        total += term
    need(0 < x < 50)
    return total, total + term*x/(50-x)


q, pi0, pi1 = F('.303'), F('3.14159265'), F('3.14159266')
a0, a1 = q*q/(6*pi1**2), q*q/(6*pi0**2)
m0, m1 = F('.28611'), F('.28612')
a, c, R = F('.001551'), F('5.65e-9'), 10**6
e = F('2.718')
need(exp_box(F(1))[0] > e and F('.00155') < a0 < a1 < a)
# Check exponential brackets by powers to keep the series short.
lo, hi = F('13.81551'), F('13.81552')
need(exp_box(lo/10)[1]**10 < R < exp_box(hi/10)[0]**10)
need(exp_box(F('1.945'))[0] > 2/m0 and exp_box(F('1.944'))[1] < 2/m1)
dP = F('2e-16')
need(3*a*m1*m1/(2*R**2) < dP)
p0, p1 = F('1.00172'), F('1.001725')
need(p0 < 1+a0*(F('1.944')-F(5,6)) and 1+a1*(F('1.945')-F(5,6))+dP < p1)
C0, C1 = F('.97858'), F('.97859')
need(C0 < 1-a1*hi and 1-a0*lo+dP < C1)
need(p1-C0 < F('.024'))
base = F('.57')
need(base < 2*m0 and c**2/base**2 < F('1e-16'))
moment = F('.002')
need(a/(10*m0*m0) < moment)
need(3*moment*c*c < F('2e-19'))
w0, dw, dn = F('.97689'), F('6e-18'), F('1e-24')
need(C0/p1-F('2e-19') > w0)
need(F('.024')*dP+2*F('2e-19') < dw)
need(c*(dP+F('2e-19'))/2 < dn)
T = 906000
need(w0*(2-c*c*T*T/2)-1 > F('.95376'))
need((1-w0)/base < F('.041') and 2*(1-w0)/base**2 < F('.143'))

# Geometric and endpoint margins. R is the initial preparation threshold.
zeta = F('1e-16')
need(e**37 > 1/zeta)
need(2*F('2000001')/base < e**16 and 2*F('5.1e10')/base < e**26)
need((1-zeta)*2*R > R and (2*m1/R)**2 < F('.001'))
need(F('.999')*a0 > F('.0015'))
need(4/(pi0**2*F('.0015')) < 300)
need(300*zeta/(1-zeta) < F('3.1e-14'))
need(a*zeta*(C1+a*38/2)/((1-zeta)*F('.93')**2) < F('1e-18'))
need(F('.95') < 1-a*26-c**2/R**2)
need(a*1100/2 < F('.95') and e**1100 > 10**450)
need(F('.0015')/4 > F('.0003') and F('2e-450') < F('.0003')*F('1e-100'))
need((2*F('2000001'))**2 < 4*F('1.001')**2*4*R**2)
need((2*m1)**2+4*R**2 < F('2000001')**2)
need((2*m1)**2+4*R**2 < (F('1.001')*2*R)**2)
need(4*(25*10**9)**2+(2*m1)**2 < F('5.1e10')**2)
need(c**2/(2*R)**2 < F('1e-29'))
need(C1+a*37/2 < F('1.01'))
need(a/(2*(99**2-1))+F('1e-29') < 1 and a/(2*(3**2-1))+F('1e-29') < 1)
need(4*(1-zeta) > 3*F('1.001'))


def compare(k, cap):
    log_max, h_min = (16, F('.946')) if k == 1 else (26, F('.93'))
    lip = F('1.27') if k == 1 else F('1.36')
    need(1-a*(37+2*log_max)/2-F('1e-16')-dP > h_min)
    need((2*F('1.01')/h_min-1)/h_min**2 < lip)
    L = pi1**2/12
    lower_log, upper_cost = L, 0
    if k != 1:
        h = F('1.001')/k
        need(h < 1 and 1/h < e**5)
        log_h = 2 if k == 4 else 5
        need(1/h < e**log_h)
        lower_log = h*h/(2*(1-h*h))
        product = h*h*(1+log_h)/(1-h)
        upper_cost = 2*a/h_min**3*(a*a*product/4
                        + (a/2)*(dP+F('1e-29'))*L + dP*F('1e-29')*26)
    lower_cost = lip*a*(26*dP+a*lower_log/2)
    loss = lower_cost+upper_cost+F('3.2e-14')+F('1e-100')
    bound = 2*loss+2*dw+T*dn
    need(bound < cap)
    print(k, 'times R, normalized acceleration difference below', float(cap),
          'computed upper margin', float(bound))


if __name__ == '__main__':
    compare(1, F('2.6e-6'))
    compare(4, F('1.2e-7'))
    compare(100, F('1.8e-10'))
    print('Checked low frequency, residue, upper edge, and common spectral mass.')
