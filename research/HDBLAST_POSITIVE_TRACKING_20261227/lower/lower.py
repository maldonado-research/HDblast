"""Certified time-integrated angular obstruction for the HDblast steering laws.

Only the Python standard library is required. All enclosures use integers.
"""
from functools import cache
from math import factorial, isqrt

Q = 10**6
S = Q**3
RATE = 50000
STEP = S//RATE
LEFT = 52*RATE//100
RIGHT = 80*RATE//100


class I:
    """Closed interval in units of 1/S."""
    __slots__ = "lo", "hi"

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    def __add__(self, b):
        return I(self.lo+b.lo, self.hi+b.hi)

    def __sub__(self, b):
        return I(self.lo-b.hi, self.hi-b.lo)

    def __mul__(self, b):
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(p)//S, -(-max(p)//S))

    def __truediv__(self, b):
        assert b.lo > 0
        return self*I(S*S//b.hi, -(-S*S//b.lo))

    def sqrt(self):
        return I(isqrt(S*self.lo), isqrt(S*self.hi)+1)


def num(n, d=1):
    return I(n*S//d, -(-n*S//d))


def exp(x):
    """Range reduction by 32, positive Taylor series, then repeated squaring."""
    assert 0 <= x.lo <= x.hi <= 32*S
    y = x*num(1,32)
    term = result = num(1)
    for k in range(1,21):
        term = term*y*num(1,k)
        result = result+term
    assert 2*S < factorial(21)
    result = result+I(0,1)
    for _ in range(5):
        result = result*result
    return result


def trig(x):
    """Taylor through degree 19 on [0,1], then double the angle three times."""
    assert 0 <= x.lo <= x.hi <= 8*S
    y = x*num(1,8)
    term = num(1)
    c,s = term,num(0)
    for k in range(1,20):
        term = term*y*num(1,k)
        piece = term if k%4<2 else num(0)-term
        if k%2:
            s = s+piece
        else:
            c = c+piece
    assert S < factorial(20)
    s, c = s+I(-1,1), c+I(-1,1)
    for _ in range(3):
        s, c = num(2)*s*c, c*c-s*s
    return c, s


pi = I(3141592653589793238, 3141592653589793239)


@cache
def segment(length, ticks, sign):
    # Elapsed time in half steps. Integrate each harmonic with lag .005.
    t = num(ticks, 2*RATE)
    decay = num(1)/exp(t*num(200))
    if sign == 0:
        return decay, num(1), num(1)-decay
    drive = num(3)
    response = drive*(num(1)-decay)
    for i, coef in ((1,4*sign),(2,1)):
        w = num(i*1000,length)*pi
        c,s = trig(w*t)
        k = w*num(1,200)
        drive = drive+num(coef)*c
        response = response+num(coef)*(c-decay+k*s)/(num(1)+k*k)
    return decay, drive*num(1,8), response*num(1,8)


@cache
def gate(index):
    """Relaxed unit command and rate at a time-cell center."""
    if index < LEFT:
        return num(0), num(0)
    a = num(0)
    for start,end,sign in ((520,600,-1),(600,635,0),(635,697,1)):
        length = end-start
        ticks = 2*index+1-2*start*RATE//1000
        n = 2*length*RATE//1000
        decay, drive, response = segment(length, min(n,ticks), sign)
        a = decay*a+response
        if ticks < n:
            return a, (drive-a)*num(200)
    a = a/exp(num(2*index+1-2*697*RATE//1000,2*RATE)*num(200))
    return a, num(-200)*a


e = num(9,5)
A = (num(1)+e*e).sqrt()
g = num(3)*A/e-e/A
sigma0 = (A-(A*A-num(8)/(e*e)).sqrt())/(num(2)*e)


def sigma(s):
    return g/(num(8)+(g/sigma0-num(8))*exp(g*(s-num(1,20))))


@cache
def thermal(i):
    z = sigma(I(i*STEP, (i+1)*STEP))
    J = z*(g-num(8)*z)
    assert J.lo > 0 and (num(16)*z-g).hi < 0
    y = z/num(10278215,10**8)
    f = num(101,80000)*J/(y*y*y.sqrt())
    rate = num(3,2)*g-num(4)*z
    assert f.lo > 0 and rate.lo > 0
    return J,f,f*rate


def profile(mode, i):
    taps = {'A': ((1,0),(3,120)), 'B': ((3,60),(1,180))}
    a, v = num(0), num(0)
    for weight,delay in taps[mode]:
        h, dh = gate(i-delay*RATE//1000)
        a = a+num(weight,1000)*h
        v = v+num(weight,1000)*dh
    # Expand center enclosures to the full cell. |a'| < .165, |a''| < 11.
    da = 165*STEP//2000
    dv = 11*STEP//2
    a = I(max(0,a.lo-da), min(4*S//1000,a.hi+da))
    v = v+I(-dv,dv)
    speed = num(3)*(num(1)-a)*(a*(num(2)-a)).sqrt()*v
    J,f,df = thermal(i)
    return J,f,speed,num(0)-speed-num(5,4)*df


def quantile(y, upper):
    """Enclose G^{-1}(y/S) in units of 1/S by bisecting its cube root."""
    assert 0 <= 4*y < 5*S
    lo,hi = 0,Q
    while hi-lo>1:
        k = (lo+hi)//2
        v = k**3
        if (S+k*Q*Q+8*v-8*y)**3 <= (S-v)*S*S:
            lo = k
        else:
            hi = k
    return (hi if upper else lo)**3


def prefix(data):
    out = [0]
    for x in data:
        out.append(out[-1]+x)
    return out


def shift_bounds(vel, steps):
    # A starting point at fraction z of cell i gives a convex combination
    # of sums over 'steps' cells starting at i and at i+1.
    lower = prefix(v.lo for v in vel)
    upper = prefix(v.hi for v in vel)
    lows = [lower[i+steps]-lower[i] for i in range(len(lower)-steps)]
    highs = [upper[i+steps]-upper[i] for i in range(len(upper)-steps)]
    return [min(a,b) for a,b in zip(lows,lows[1:])], [max(a,b) for a,b in zip(highs,highs[1:])]


def bound(data, tau, lag, advance):
    alpha = (num(1)/exp(num(lag,tau))).lo
    total = 0
    span = lag+advance
    for side in (2,3):
        vel = [row[side] for row in data]
        bad = prefix(v.lo<=0 for v in vel)
        first,_ = shift_bounds(vel,span)
        _,last = shift_bounds(vel,advance)
        for i in range(len(data)-span):
            if bad[i+span+1] != bad[i]:
                continue
            J,f = data[i][:2]
            K,m = data[i+lag][:2]
            u = quantile(first[i]*STEP//f.hi, False)
            v = quantile(-(-last[i+lag]*STEP//m.lo), True)
            total += max(0,alpha*J.lo*u-S*K.hi*v)
    energy = (sigma(I(LEFT*STEP))-sigma(I(RIGHT*STEP))).hi
    # Floor to hundredths of a part per million.
    return 10**8*total//(S*S*RATE*energy)


def main():
    assert STEP*RATE == S and RATE%1000 == 0
    assert (num(4,1000)*pi*num(1000,62)*num(3,4)).hi < num(165,1000).lo
    assert (num(4,1000)*pi*pi*num(1000,62)*num(1000,62)).hi < num(11).lo
    # Check the interior crossing for the translating example.
    for k, side in ((1251565,1), (1251566,-1)):
        b = num(k,10**6)
        gap = num(9)/exp(num(3)-b)-b*b
        assert (num(side)*gap).lo > 0
    expected = {('A',5):523, ('A',8):1826, ('B',5):1024, ('B',8):3335}
    for mode in 'AB':
        data = [profile(mode,i) for i in range(LEFT,RIGHT)]
        for tau,lag in ((5,8),(8,13)):
            result = bound(data,tau,lag,tau)
            assert result == expected[mode,tau]
            print(mode, 'lifetime',tau,'steps, lag',lag,'steps, lower bound',
                  f'{result//100}.{result%100:02d}', 'ppm')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions.')
    main()
