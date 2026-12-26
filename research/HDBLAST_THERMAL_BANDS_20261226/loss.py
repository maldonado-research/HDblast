"""Uniform capacity loss over a fixed interval. See loss.md."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from runpy import run_path

p = run_path(str(Path(__file__).with_name('ports.py')))
root, cube = p['root_bounds'], p['power_two_thirds']
end, fall = Q('.635'), Q('.697')


def edge(s, upper):
    # Only used on the falling edge. 333/106 < pi < 355/113.
    assert end <= s <= fall
    pi = Q(333,106) if upper else Q(355,113)
    x = pi*(s-end)/Q('.124')
    m = 6 if upper else 7
    poly = sum((-x*x)**k/factorial(2*k) for k in range(m+1))
    c = max(0, min(1, poly))
    a = Q('.004')*c**4
    return root((a*(2-a))**3)[int(upper)]


def ratio(s, q, upper):
    # Bound r=V/Sigma at full launch. q is an outward bound on the inner q.
    _,_,hl,hh,bl,bh,fl2,fh2 = p['source'](s-Q('.05'),800)
    alpha = p['e']*(hh/bl if upper else hl/bh)/6
    f = root(fh2 if upper else fl2)[int(upper)]
    z = q+f
    t = cube(z*z)[int(upper)]
    u = cube(q*q)[int(not upper)] if q else 0
    assert 0 <= u < t < Q('.015')
    a, mean = Q(1,2), Q(0)
    for k in range(1,9):
        mean += 3*a*(z*t**k-q*u**k)/((3+2*k)*f)
        a *= Q(2*k-1,2*k+2)
    if upper:
        mean += t**9/(1-t)
    assert 0 < mean < Q('.0071')
    return alpha*mean


def enough(loss, r):
    return ((1-loss)*Q('1.01'))**2*(1-r)**5 >= 1


def verify():
    p['verify']()
    offset = Q('1e-8')
    # Both bands fit through the plateau. A smaller edge can only help.
    assert enough(Q('.0063184'), ratio(end,edge(end,True)+offset,True))
    assert enough(Q('.0063184'), ratio(Q('.80'),offset,True))
    # At one time even the unshifted band fails. A larger edge only hurts.
    s = Q('.63536')
    q = edge(s,False)
    assert not enough(Q('.0063183'),ratio(s,q,False))
    cells = [(end,fall)]
    count = 0
    while cells:
        a,b = cells.pop()
        if enough(Q('.0063180'),ratio(b,edge(a,True)+offset,True)):
            count += 1
        else:
            assert b-a > Q('1e-10')
            cells.extend([(a,(a+b)/2),((a+b)/2,b)])
    print('Falling edge covered by',count,'rational subintervals.')
    print('Continuum capacity loss limit between 0.63180% and 0.63183%.')

    # Shifted harmonic count. Lower bound from modes.py. Upper counts all n>=2.
    assert (1-Q('.0057'))*Q('.9994') >= 1-Q('.0063180')
    assert q*10**18 > 88000**3
    h = Q(1,88000)
    extra = 24*h+4*h*(8+6*h)+6*h*h*(3+2*h)+5*h**3*(2+h)
    assert (1-Q('.00635'))*(1+extra/24) < 1-Q('.0063183')
    print('Shifted harmonic power sufficient at 0.57% loss and insufficient at 0.635%.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    verify()
