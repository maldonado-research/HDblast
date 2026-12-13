"""Contraction on a quadratic potential. Outward bounds in proper time."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

A, p, a = map(F, ('.0452588', '.01272', '.94'))
C = 4*p+2*p*p
Hlimit, fcap = F('.01858'), F('4e-9')


def inputs():
    # Geometric, energy and wave assumptions for the extension.
    assert (C-A)**2 < 2*C*Hlimit**2
    assert C*a*a < A
    emax = F('.02')
    assert ((F('.028')*25*10**9)**2*F('2.001e-25')*emax <
            (a*F('.00005'))**2)
    assert F('5e-53')+F('.01313')+F('.00005')/6 < a**6*emax
    assert F('.2')**2 == 2*emax
    # b_s^2 on phi>=.00123, using its fifth power.
    x = F(1230)
    assert (95**2/(1+(x/69)**2)**2)**5 < F('.0052')**5*(x*x+F('.01'))
    # Quadratic gate, then q=u/sqrt(2V) in [0,.4].
    assert (F('.159')+F('.2')*(F('.00125')-F('.001215')))**2 < 2*p < F('.16')**2
    assert F('.03') < F('.4')*F('.159')
    assert F('.2')*F('.00614') < F('.00123')
    assert F('.159')*(1-F('.2')*F('.4')*9)*F('1e-7') > fcap
    assert F('.2')*(1+F('.4')**2)+F('1e-7') < (F('.75')-3*Hlimit)*F('.4')
    assert F('.08')-F('1e-7') > 0
    assert F('.2')*F('.16') == F('.032')
    # Kinetic coefficient in the gravity inequality.
    assert (1-F('2.2e-48'))/(1+F('1e-43')) > F('.9995')


def down(x):
    scale = 10**16
    return F((x*scale)//1,scale)


def up(x):
    return -down(-x)


def bound(mass, deadline, speed='.014', rate='.0134'):
    m, end = F(mass), F(deadline)
    G, h = F('1.0052'), F('.002')
    assert end/h == int(end/h) and end+F('.03') < 9 and G*h < 1
    v, q = p, F(speed)/F('.16')
    x, n = F(1), -F(rate)
    highest = n
    for i in range(int(end/h)):
        w = down((1-G*h)*(q+h*(m-F('1e-7'))))
        low = min(q,w)
        assert 0 <= low <= F('.4')
        amax = max(0,(4+2*v-F('1.999')*low**2)*v)*x-A
        n1 = up(n+h*amax)
        x = up(x+2*h*n+h*h*amax)
        assert x > 0 and n1 < 0
        highest = max(highest,n1)
        v, q, n = up(v/(1+2*m*h*low)),w,n1
        if C*x <= A or (C*x-A)**2 < 2*C*n*n:
            print('m >=',mass,'u >=',speed,'rejection by',str((i+1)*h),
                  'maximum upper bound for scaled contraction',float(highest))
            return
    raise AssertionError('No rejection within deadline')


if __name__=='__main__':
    inputs()
    bound('.080','8.9')
    bound('.095','6')
    bound('.100','5.5')
    bound('.125','4')
    bound('.125','5.7','0','.013058')
