"""Outward rational bounds for the corrected injection law. Python 3.12."""
from fractions import Fraction as Q
from math import factorial

TAU = Q('.0001624')
MAX_TIME = 2 * TAU
PI_UP = Q(22, 7)
EDGE_SPEED = 98
SHAPE = Q('.8843')
NEED = Q('.441')
SUPPLY = Q('.4745')


def exp_lower(x, n):
    return sum(x**j / factorial(j) for j in range(n+1))


def width_squared_lower(xi):
    """Effective age xi. The source density decreases as exp(g xi) increases."""
    e, ref = Q('1.8'), Q('.10278215')
    al, ah = Q('2.05912602'), Q('2.05912603')
    bl = Q('1.33073821')
    assert al**2 < 1 + e**2 < ah**2 and bl**2 < 1 + e**2 - 8/e**2
    gl, gh = 3*al/e-e/al, 3*ah/e-e/ah
    sigma0_hi = (ah-bl)/(2*e)
    assert 0 < 8*sigma0_hi < gl and xi > 0
    sigma_hi = gh / (8 + (gl/sigma0_hi - 8)*exp_lower(gl*xi, 20))
    assert 0 < 8*sigma_hi < gl
    return (Q('1.01')/800)**2 * ref**5 * (gl-8*sigma_hi)**2 / sigma_hi**3


def speed():
    delta = Q('.004')
    for age, scale, floor, limit in (
        ('.52', '.16', '.000199', Q(1, 2)),
        ('.555', '.16', '.000225', Q(5, 6)),
        ('.635', '.124', '.000296', Q(5, 6)),
    ):
        assert width_squared_lower(Q(age)-Q('.05')) > Q(floor)**2
        bound = 18*delta**3 * (4*PI_UP/Q(scale))**2 * limit**5 * (1-limit)
        assert bound < (EDGE_SPEED*Q(floor))**2
    print('Normalized edge speed below', EDGE_SPEED)


def angular_shape():
    """Bound a whole half-band by monotonicity on intervals in x = u^(1/3)."""
    steps = 4000
    stop = 3175
    assert Q(stop, steps)**3 > Q(1, 2) > Q(stop-1, steps)**3
    speed_bound = EDGE_SPEED + Q(5, 4)*Q('3.84')
    a = 1 + MAX_TIME*Q('.70')
    b = MAX_TIME*speed_bound / 36
    worst = Q(0)
    for i in range(stop):
        left, right = Q(i, steps), Q(i+1, steps)
        # An upper enclosure of (1-left^3)^(1/3) suffices.
        lo, hi = 0, 10**8
        while hi - lo > 1:
            k = (lo + hi)//2
            if (k*steps)**3 <= (steps**3-i**3)*10**24:
                lo = k
            else:
                hi = k
        y = Q(hi, 10**8)
        assert y**3 >= 1-left**3
        ratio = left/y
        d = left**2 + (1+ratio**2)/24
        upper = a*right**2/d + b*right*(1-ratio**5)/d**3
        worst = max(worst, upper)
    assert worst < SHAPE
    print('Shape upper enclosure', float(worst))


def demand():
    edge, L = Q('.0071'), Q('2.56')
    assert 1 - Q('.24') - TAU*L > Q('.75')
    scale = Q('2.02') * NEED
    assert scale*(1 - Q('2.5')*(Q('.336')*edge + TAU*L)) > SHAPE
    # During turn-on G' >= 1, w = 1-v^2, w' <= 10 pi v.
    a = SHAPE - Q('.6')*scale
    b = MAX_TIME*10*PI_UP
    c = scale*(1-Q('2.5')*(Q('.24')*edge + TAU*L)) - SHAPE
    assert a > 0 and 4*a*c > b*b
    print('Needed per angle and branch below', float(NEED), 'including turn-on')


def supply():
    # Re-evaluate the previous harmonic and entropy bounds at higher precision.
    h = Q(1, 2000)
    dmin, dmax = Q('.08')/Q('1.41'), Q('.08')/Q('.68')
    i4_hi = 24*(1 + Q(1, 32) + Q(1, 64))
    e16 = exp_lower(Q(16), 60)
    tails = Q('.2')**4/4 + 48*sum(Q(16**i, factorial(i)) for i in range(5))/e16
    cost = 3*dmax + tails + 2*h*(i4_hi/(2*dmin)+12) + 12*h + h*h*(3+2*h)
    lower = Q(1, 2)-cost/24
    assert lower > SUPPLY and SUPPLY * Q('.93') > NEED
    partial = Q('.0121') * Q(5, 4)
    total = 24*(1-MAX_TIME*Q('2.56'))/(4*Q('1.01'))
    excess = (1-1/e16)/16 * (1-partial/total)
    assert total > Q('5.9') and excess > Q('.062')
    print('Supply lower estimate', float(lower), 'and entropy excess above 0.062 at w >= 1/2')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    speed()
    angular_shape()
    demand()
    supply()
