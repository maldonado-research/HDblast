"""Sufficient conditions for a first turn. Only rational operations are needed."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise SystemExit('Keep assertions enabled.')


def row(E, v, T, W, W1, J1):
    # Initial density cap, potential floor, deadline, widths, momentum threshold.
    E, v, T, W, W1, J1 = map(Q, (E, v, T, W, W1, J1))
    p, r, a, I, tau = map(Q, ('.01272', '.962', '.999', '.00001', '.000011'))
    assert 0 < v <= p <= E
    assert Q('.000314')**2*Q('.001') < (tau*a*r)**2
    assert tau*(1-r)/r < Q('.00000045')
    B = E-v+I+Q('.00000045')
    D = B/r**6
    assert D < Q('.001') and 2*D < Q('.038')**2
    assert v+D < Q('.014')
    assert Q('2.4e-45')*Q('.03')**2 < Q('2.2e-48') < v
    assert 2*Q('1e-17')+2*Q('2.4e-45')*Q('1.014') < Q('1e-12')
    assert 4*(v+D)+2*(v+D)**2 < 1
    ell = (1+r*r)/r**4
    L = 2*Q('1.014')*B
    C = 4*v+2*v**2-2*D**2-Q('1.014')*tau-Q('1e-12')+L*ell
    A = 1/(Q('4.699')*a)**2+L*(1+ell)
    k2, b, beta = 2*C, Q('.0138')+I, 2*r*r
    assert 0 < k2 < Q('.11') and C-A/r**2 > Q('.0006')
    assert b+D+Q('.06')*(1-r)/r < Q('.03')
    # Positive rise of the comparison solution and radius protection.
    assert C > A and (C-A)**2 > k2*b*b
    floor = C*(r*r+Q('.56')*D)-A
    assert max(floor,0)**2 < (C-A)**2-k2*b*b
    assert 0 < 1/Q('.28')-beta and (1/Q('.28')-beta)**2 < beta**2-k2
    # Bound sinh(k T)/k below and cosh(k T) above with a geometric tail.
    w = k2*T*T
    sh = T*sum(w**i/factorial(2*i+1) for i in range(11))
    ch = sum(w**i/factorial(2*i) for i in range(11))
    assert w < 23*24
    ch += w**11/factorial(22)/(1-w/(23*24))
    assert (C-A)*sh-b*ch > D
    # Width, damping primitive, strict derivative at a zero.
    assert T*T*2*D < W**2 and T*D < W1**2 < W**2
    assert 95**10*Q(69,1200)**20 < Q('.08')**10*1200**2
    assert Q('.08')**2*Q('.0012')/Q('3.4') < Q('2.5e-6')
    assert (1-r**3)*Q('2.5e-6') < Q('3e-7')
    assert (1-r**3)*(W1+Q('2.5e-6')) < J1
    assert Q('.01')**2+(Q('.01')+Q('.08')*Q('.038'))**2 < Q('.0006')
    print('E, V, T, W, W1, J1', *map(float,(E,v,T,W,W1,J1)))


if __name__ == '__main__':
    row('.01302','.01269','4.7','.14','.045','.005')
    row('.01302','.01263','6.8','.22','.059','.0065')
    row('.01313','.01269','5.8','.20','.058','.0064')
    row('.01320','.01270','6.6','.24','.066','.0073')
    row('.01320','.01268','8.7','.32','.077','.0085')
    assert 2*Q('.01272') < Q('.16')**2
    for width, mass in [('.077','.003'),('.32','.00075')]:
        assert Q('.16')*Q(width)*Q(mass) < Q('.00004')
    print('Checked all conditional turn inequalities.')
