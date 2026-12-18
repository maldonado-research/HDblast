"""Rational inequalities for motion.md. Run python3 -I -B motion.py."""
from fractions import Fraction as Q
from math import isqrt

E, B = Q('1.8'), Q('1.125')
U = B*B-1
Z0 = 1/Q('2.466')      # upper bound on 1/a at first reception
P = Q('13.5')


def confinement():
    left, right, v0, speed = map(Q, ('1.78', '1.82', '.01', '.0103'))
    assert right-E == E-left == Q('.02')
    assert 1+right**2+speed**2 < Q('2.08')**2
    assert Q('2.059')**2 < 1+E**2 < Q('2.0592')**2
    assert 1+right**2 < Q('2.0767')**2
    slope = (3+4*right**2)/(right**2*(1+right**2)*Q('2.0767'))
    assert slope-Q('.75')/left > Q('.126')
    initial = v0**2/(2*Q('2.059')*E**3)
    radial = Q('.126')*(right-E)**2/(2*right**3)
    kinetic = speed**2/(2*Q('2.08')*right**3)
    assert initial < Q('4.17e-6') < Q('4.18e-6') < radial
    assert kinetic > Q('4.23e-6')
    assert Q('.491') < E**3/(E**3+right**3)
    assert E**3/(E**3+left**3) < Q('.509')

    sigma = Q('.218')
    assert Q('1.3307')**2 < 1+E**2-8/E**2
    assert (Q('2.0592')-Q('1.3307'))/(2*E) < Q('.203')
    assert Q('.203')*(E/left)**6 < sigma
    assert 1+left**2 > (Q('1.24')+2*right*sigma)**2
    g = (3+2*E**2)/E
    assert Q('2.557') < g/Q('2.0592') < g/Q('2.059') < Q('2.558')
    assert Q('2.557')-8*sigma-Q('.009') > Q('.80')

    def cap(lo, hi):
        return (4*right**3*hi*(Q('2.567')-8*lo)
                * (Q('2.08')+speed-2*left*lo)**2)
    step = sigma/64
    peak = max(cap(i*step, (i+1)*step) for i in range(64))
    assert peak < Q('13.314') < P < 16
    print('Layer confined. Retarded power < 13.314')


def root_down(x):
    scale = 10**9
    k = isqrt(x.numerator*scale**2//x.denominator)
    return Q(k, scale)


def first_light():
    # Right sum for the gap, left sum for the receiver. Round each
    # positive integrand outwards to avoid large common denominators.
    count, scale = 512, 10**8
    dr, dz = (2-E)/count, (Q('.5')-Z0)/count
    gap = flight = 0
    for i in range(count):
        r = E+(i+1)*dr
        gap += scale//(1+r*r-8/(r*r))
        z = Z0+i*dz
        h = root_down(U-z*z+8*z**4)
        flight += scale//(h*(B+h))+1
    assert Z0 > Q('.25')
    assert dz*flight/scale < Q('.08548') < dr*gap/scale
    print('First reception radius > 2.466')


def elapsed():
    W, H = Q('.565'), Q('.467')
    assert max(U, U-Z0**2+8*Z0**4) < W**2
    assert U-(B+W)/(32*B) > H**2
    loss = P*W/(B+W)/(H*(B+H))
    dz = (Z0-Q(1, 6))/12
    time = 0
    for i in range(12):
        hi, lo = Z0-i*dz, Z0-(i+1)*dz
        m = 8-loss*(Z0-lo)
        assert m > 0
        t = max(lo**2, min(hi**2, 1/(2*m)))
        h = root_down(U-t+m*t*t)
        assert h > 0
        time += dz/(h*(B+h))
    end = Q('.300')
    assert time < Q('.29948') < end
    print('Active retarded time < 0.29948')
    return end


def inward(end):
    slope = Q('.475')
    high = Z0+slope*end
    d = P/slope
    c = 8+d*Z0
    assert 8*c < 15*d*Z0             # (G'(q)/q)' < 0
    for q in (Z0, high):
        assert (c-d*q)*q**4-q**2+1-2*slope > 0
    assert 1/high > Q('1.8247') > Q('1.82')
    print('Inward radial signal remains above radius 1.8247')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    confinement()
    first_light()
    inward(elapsed())
