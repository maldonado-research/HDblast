"""Outward-rounded enclosure of the static emitter benchmark. Python 3.12+.

At order j the series coefficients are divided derivatives f^(j)/j!.
All interval endpoints are integer multiples of 10^-26. No binary floats
enter the inequalities. Run python3 -I -B certificate.py from this folder.
"""
from math import isqrt
from fractions import Fraction as Q

SCALE = 10**26


class I:
    """Closed interval, stored as scaled integers."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        if lo > hi:
            raise ArithmeticError("empty interval")
        self.lo, self.hi = lo, hi

    def __add__(self, b):
        return I(self.lo+b.lo, self.hi+b.hi)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, b):
        return self+(-b)

    def __mul__(self, b):
        v = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return I(min(v)//SCALE, -(-max(v)//SCALE))

    def __truediv__(self, b):
        if b.lo <= 0:
            raise ArithmeticError("denominator not proved positive")
        return self*I(SCALE**2//b.hi, -(-SCALE**2//b.lo))

    def root(self):
        if self.lo <= 0:
            raise ArithmeticError("radicand not proved positive")
        return I(isqrt(SCALE*self.lo), isqrt(SCALE*self.hi)+1)

    def inside(self, lo, hi):
        return lo*SCALE < self.lo and self.hi < hi*SCALE

    def show(self, d=16):
        f = 10**(26-d)
        def fmt(n):
            return ('-' if n < 0 else '') + str(abs(n)//10**d) + '.' + str(abs(n)%10**d).zfill(d)
        return '['+fmt(self.lo//f)+', '+fmt(-(-self.hi//f))+']'


def num(n, d=1):
    return I(n*SCALE//d, -(-n*SCALE//d))


ZERO, ONE, TWO, FOUR, E, B = [num(n,d) for n,d in [(0,1),(1,1),(2,1),(4,1),(9,5),(9,8)]]
A = (ONE+E*E).root()
C = TWO*A-ONE/A


def verify_bounds():
    # K decreases in mass, using D²/(A+D) and 4D-C increasing in D.
    def K(mu):
        d = (ONE+E*E-mu/(E*E)).root()
        return TWO*d*d*(FOUR*d-C)/(E*(A+d))
    for i in range(128):
        lo, hi = num(i,16), num(i+1,16)
        assert K(hi).lo > 0 and (hi*K(lo)).hi < 13*SCALE
        if i >= 32:
            assert (lo*K(hi)).lo > 7*SCALE
    w0 = (num(33,64)).root()
    c0 = num(719,1000)
    h = num(457,1000)
    assert w0.hi < c0.lo
    assert (num(17,64)-(B+c0)/(num(32)*B)-h*h).lo > 0
    assert Q(8)-13/(3*Q('1.582')*Q('.457')) > 2
    assert Q(1,2)/Q('1.844') > Q('.271')
    assert Q(1,2)/Q('1.582') < Q('.317')
    assert Q(1,160)/Q('.457')**3 < Q('.066')
    r = 13*Q('.317')/(160*Q('1.582')*Q('.457')**2)
    assert 0 < r < 1 and 1/(1-r) < Q('1.09')
    t = Q('.066')*Q('1.09')*13
    assert 1-t*Q('.092') > 0
    assert (1+t*Q('.317'))/(1-t*Q('.092')) < Q('1.42')
    assert 7*Q('.271')-13*Q('.092')*Q('1.42') > 0
    # Derivative bounds used to cover the full Taylor step, including
    # Bloch components whose Euclidean norm cannot exceed Y.
    h0, x0 = Q('.457'), Q('1.582')
    assert 13/(h0*x0) < 19 and 13/(2*h0*x0**2) < 6
    assert 1/(h0*x0) < 2 and 1/h0 < 3
    assert 6+6*Q('2.486')/h0 < 40


class Jet:
    """Truncated power series with interval coefficients."""
    def __init__(self, data):
        self.a = data

    def __add__(self, b):
        return Jet([x+y for x,y in zip(self.a,b.a,strict=True)])

    def __sub__(self, b):
        return Jet([x-y for x,y in zip(self.a,b.a,strict=True)])

    def __mul__(self, b):
        assert len(self.a) == len(b.a)
        return Jet([sum((self.a[j]*b.a[n-j] for j in range(n+1)), ZERO)
                    for n in range(len(self.a))])

    def __truediv__(self, b):
        assert len(self.a) == len(b.a)
        out = []
        for n, v in enumerate(self.a):
            out.append((v-sum((out[j]*b.a[n-j] for j in range(n)), ZERO))/b.a[0])
        return Jet(out)

    def root(self):
        out = [self.a[0].root()]
        for n in range(1,len(self.a)):
            out.append((self.a[n]-sum((out[j]*out[n-j] for j in range(1,n)), ZERO))
                       /(TWO*out[0]))
        return Jet(out)


def jets(z0, initial, order):
    # s=1/2-1/a. Build each successive coefficient from known inputs.
    mu, Y, u, eta, b, v = out = [Jet([q]) for q in initial]
    for n in range(order):
        one,two,four,e,B0,A0,c = [Jet([q]+[ZERO]*n) for q in (ONE,TWO,FOUR,E,B,A,C)]
        z = Jet(([z0,-ONE]+[ZERO]*n)[:n+1])
        d = (one+e*e-mu/(e*e)).root()
        z2 = z*z
        sigma = B0+Y*z2*z2
        h = (sigma*sigma-one-z2+mu*z2*z2).root()
        x = sigma+h
        clock = one/(x*h)
        power = two*e*d*d*(A0-d)*(four*d-c)
        loss = power*clock
        gain = loss/(two*x)
        rhs = (Jet([ZERO]*(n+1))-loss, gain, clock, one/h,
               gain+(four*v-two*b)/h, (Jet([ZERO]*(n+1))-four*b-two*v)/h)
        for y, derivative in zip(out, rhs, strict=True):
            y.a.append(derivative.a[n]/num(n+1))
    return out


def enclose(steps=128, order=9):
    h = num(1,3*steps)
    state = [num(8), ZERO, ZERO, ZERO, ZERO, ZERO]
    for i in range(steps):
        z = num(1,2)-num(i,3*steps)
        local = jets(z,state,order-1)
        # A priori derivative bounds for every exact solution on the step.
        tube = [q+I(-r*h.hi,r*h.hi) for q,r in zip(state,(19,6,2,3,40,40),strict=True)]
        remainder = jets(I(z.lo-h.hi,z.hi),tube,order)
        for j,(a,r) in enumerate(zip(local,remainder,strict=True)):
            y = r.a[order]
            for term in reversed(a.a):
                y = term+h*y
            state[j] = y
    mu,Y,u,eta,b,v = state
    return mu,Y,u,eta,(Y-b)/TWO,Y*(B+num(15,64).root())/FOUR


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify_bounds()
    print('Power and adjoint bounds passed')
    rows = (
        ('mass','3.9418175073553','3.9418175073554'),
        ('total Y','1.2335324340157','1.2335324340158'),
        ('retarded time','0.3825552618271','0.3825552618272'),
        ('conformal time','0.6326182342340','0.6326182342341'),
        ('visible Y','0.4273753247661','0.4273753247662'),
        ('fraction of unrestricted total','0.4962263275028','0.4962263275029'),
    )
    for (label,lo,hi),val in zip(rows,enclose(),strict=True):
        assert val.inside(Q(lo),Q(hi)), label
        print(label,val.show())
