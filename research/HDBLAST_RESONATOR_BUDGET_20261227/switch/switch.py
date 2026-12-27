"""Rational checks for the isolated two-oscillator gate and shared hold test.

Run with python3 -IB switch.py. Inputs inherited from the tracking study are
identified in switch.md. Decimal approximations are for display only.
"""
from fractions import Fraction as Q
from math import factorial, isqrt


def gate():
    cap = Q('.932')
    assert Q('.442') / Q('.4745') < cap
    z = Q('1.31')
    assert 0 < z < Q('3.14') / 2
    lower = z - z**3 / 6 + z**5 / 120 - z**7 / 5040
    assert lower > 0 and lower**2 > cap
    peak = z / (Q('.98') * Q('1e-5'))
    assert peak < 136000
    print('Peak coupling below', float(peak), 'for a 1e-5 gate')


def root(x):
    scale = 10**18
    m = isqrt(x.numerator * scale**2 // x.denominator)
    return Q(m, scale), Q(m + 1, scale)


def exp_pair(x):
    assert 0 <= x < 1
    a = sum(x**i / factorial(i) for i in range(16))
    return a, a + 2 * x**16 / factorial(16)


def launch():
    e = Q('1.8')
    al, ah = root(1 + e*e)
    bl, bh = root(1 + e*e - 8/e**2)
    gl, gh = 3*al/e - e/al, 3*ah/e - e/ah
    il, ih = (al-bh)/(2*e), (ah-bl)/(2*e)
    assert gl/ih > 8
    xl, xh = Q('.05'), Q('.050014')
    sl = gl / (8 + (gh/il - 8)*exp_pair(gh*xh)[1])
    sh = gh / (8 + (gl/ih - 8)*exp_pair(gl*xl)[0])
    assert 0 < sl < sh and 0 < 16*sl-gh < 16*sh-gl < Q('.70')
    # Sigma*(g-8*Sigma) decreases with Sigma on this rectangle.
    assert sh*(gl-8*sh) > Q('.1958')
    assert sl*(gh-8*sl) < Q('.19582')
    assert al-2*e*sh > 0 and e/(6*(al-2*e*sh)) < Q('.219703')
    assert (Q('1.01')*Q('.1958')/800)**2 * (Q('.10278215')/sh)**5 > Q('5e-5')**2


def pressure():
    d0 = Q('.00048561608106')  # Previous angular integral enclosure.
    assert (2-Q('.0071'))/(3*(1-Q('.0071'))) < Q('.67')
    width = Q('1e-5')
    d = d0 / (1-Q('.67')*Q('3.84')*width)
    corr = 8*(Q('.205')*width)**2 / Q('.1958')
    room = 3*(Q('.219703')*(d+corr) - Q('5e-6')/Q('.19582') - Q('.00016')/2)
    assert room < Q('3.50e-6')
    print('Upper enclosure on radiation inventory per current', float(room))


def shared_hold():
    assert 1-Q('3.84')*Q('1.4e-5') > Q('.9999')
    assert Q('.6249')*Q('.9999') > Q('.6248')
    assert Q('5e-5')*Q('.6249') > Q('.03')**3
    assert Q('.49')**2 > Q(1, 8) and 1/(36*Q('.49')**2) < Q('.12')
    life = Q('.00032')
    shape = (1-life*(Q('3.84')+Q('2.56')))*Q(6, 7)-life*Q('3.84')*Q('1.25')*Q('.12')
    assert shape > Q('.85')
    floor = 24*Q('.85')*Q('.9999')*Q('.1958')/(2*Q('25.2')*Q('1.01')*Q('.19582'))
    assert floor > Q('.40')
    # Max channel spacing via d sqrt(n^2-1)/dn < 2 for n >= 2.
    assert 2/(Q('1.8')*Q('.03')) < 1000
    assert 136000//80000 == 137000//80000 == 1
    assert Q('.63')**2 < Q('.40')
    assert Q('.63') / 137000 > Q('4.5e-6')
    cost = Q('4e-6')*Q('.1958')/Q('.19582')
    assert cost > Q('3.99e-6')
    print('Lower enclosures on transmission and inventory per current', float(floor), float(cost))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    gate()
    launch()
    pressure()
    shared_hold()
