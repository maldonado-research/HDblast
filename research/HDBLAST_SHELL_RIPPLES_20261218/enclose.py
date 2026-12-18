"""Outward bounds on the two-sided vacuum junction determinant for ell=2.

Standard Python only, with assertions enabled. See certificate.md.
"""
from fractions import Fraction as F
from math import isqrt

SCALE = 10**65
E = F(9, 5)
L = 8
ORDER = 80
RHO = F(3, 5)


class Box:
    """Integer endpoints with common implicit denominator SCALE."""
    def __init__(self, a, b=None):
        self.lo = a
        self.hi = a if b is None else b
        assert type(self.lo) is type(self.hi) is int and self.lo <= self.hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        b = box(other)
        return Box(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = box(other)
        q = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Box(min(q)//SCALE, -(-max(q)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        assert b.lo > 0
        return self*Box(SCALE**2//b.hi, -(-SCALE**2//b.lo))

    def root(self):
        assert self.lo > 0
        return Box(isqrt(self.lo*SCALE), isqrt(self.hi*SCALE)+1)

    def radius(self):
        return max(abs(self.lo), abs(self.hi))

    def __repr__(self):
        def show(i):
            sign = '-' if i < 0 else ''
            a, b = divmod(abs(i), 10**20)
            return f'{sign}{a}.{b:020d}'
        d = SCALE//10**20
        return '[' + show(self.lo//d) + ', ' + show(-(-self.hi//d)) + ']'


def box(x):
    if isinstance(x, Box):
        return x
    assert isinstance(x,(int,F))
    return Box(x.numerator*SCALE//x.denominator,
               -((-x.numerator*SCALE)//x.denominator))


class Poly:
    """Short exact polynomials, lowest degree first."""
    def __init__(self, *coeff):
        self.p = list(map(F, coeff))

    def __getitem__(self, i):
        return self.p[i] if 0 <= i < len(self.p) else F(0)

    def __add__(self, b):
        b = poly(b)
        return Poly(*(self[i]+b[i] for i in range(max(len(self.p),len(b.p)))))

    __radd__ = __add__

    def __neg__(self):
        return Poly(*(-v for v in self.p))

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        b = poly(b)
        out = [F(0)]*(len(self.p)+len(b.p)-1)
        for i,x in enumerate(self.p):
            for j,y in enumerate(b.p):
                out[i+j] += x*y
        return Poly(*out)

    __rmul__ = __mul__


def poly(q):
    return q if isinstance(q,Poly) else Poly(q)


def system(t, s, outer, E=E):
    # t = (r/e)^2 on the inside, (e/r)^2 on the outside.
    # Z = (psi, X)/t on both sides for ell=2. t Q Z_t = B Z.
    g = 8*t*(1/E**2) if outer else Poly(0)
    w = t if outer else Poly(1)
    r2w = Poly(E**2) if outer else E**2*t
    fe = 1+E**2-(8/E**2 if outer else 0)
    f = w*(1-g)+r2w
    j = 2*g-1
    C = L+3*j
    P = r2w*(s*s*fe/L)
    Q = f*C
    a = Q + 3*P*C - 12*g*f
    b = w*C - 3*(r2w+g*w+3*P)
    c = C*((L-4)*f+L*P+(3*P-f)*j)
    d = -3*(f+P)*C
    z = F(-1 if outer else 1,2)
    return Q, (z*a-Q, z*b, z*c, z*d-Q)


def step(x, h, s, outer, initial, E=E):
    t = Poly(x,h)
    Q,B = system(t,s,outer,E)
    if x:
        Q,B = t*Q,tuple(h*p for p in B)
    # At the origin z Q Z' = B Z, elsewhere Q Z' = B Z.
    shift = int(bool(x))
    degree = max(len(Q.p)-1, max(len(p.p) for p in B)-1+shift)
    assert 1 <= degree <= ORDER
    def bnorm(j):
        a,b,c,d = (p[j] for p in B)
        return max(abs(a)+abs(b),abs(c)+abs(d))
    # Uniform infinity-norm induction for every n > ORDER.
    lower = Q[0]-(0 if x else bnorm(0)/F(ORDER+1))
    bound = sum((abs(Q[j])+bnorm(j-shift)/F(ORDER+1))/RHO**j
                for j in range(1,degree+1))
    assert 0 < bound < lower, (x,h,bound,lower)
    terms = [initial]
    for n in range(1,ORDER+1):
        v = [box(0),box(0)]
        for j in range(1,min(n,degree)+1):
            a,b,c,d = (p[j-shift] for p in B)
            r = (n-j)*Q[j]
            y,z = terms[n-j]
            v[0] += (a-r)*y+b*z
            v[1] += c*y+(d-r)*z
        if x:
            terms.append(tuple(y/(n*Q[0]) for y in v))
        else:
            a,b,c,d = (p[0] for p in B)
            a,d = n*Q[0]-a,n*Q[0]-d
            det = a*d-b*c
            assert det > 0
            terms.append(((d*v[0]+b*v[1])/det,(c*v[0]+a*v[1])/det))
    # max of the last degree coefficients suffices for the first induction block.
    amp = max(v.radius() for z in terms[-degree:] for v in z)
    extra = -((-amp*RHO)//(1-RHO))
    tail = Box(-extra,extra)
    return tuple(sum(row)+tail for row in zip(*terms))


def side(s,outer,E=E):
    fe = 1+E**2-(8/E**2 if outer else 0)
    p = s*s*fe/L
    start = (1,(L-3)*(1+p)/(1+3*p) if outer else F(1))
    _,B = system(Poly(0),s,outer,E)
    a,b,c,d = (t[0] for t in B)
    assert a+b*start[1] == c+d*start[1] == 0
    x = F(0)
    yz = tuple(map(box,start))
    while x < 1:
        h = min(F(1,32) if not x else x/7, 1-x)
        yz = step(x,h,s,outer,yz,E)
        x += h
    y,z = yz
    g = 8/E**2 if outer else F(0)
    j = 2*g-1
    C = L+3*j
    R = s*s*E**2/L
    H = (E**2+g)/fe
    D = box(fe).root()
    c = D/E
    a = c*H
    phi = 3*(H+3*R)*z/C - (2+3*R-12*g/C)*y
    V = z/(E*D)
    U = 3*R*(V-(a-c)*y)-2*V-(a-c)*phi
    return (phi,y,U,V), (a,c,1-3*g/E**2-a*a,c*(a-c))


def slopes(s,E=E):
    out,ko = side(s,True,E)
    inside,ki = side(s,False,E)
    return tuple(det(out,ko,inside,ki,2+3*slope) for slope in (0,1))


def det(out,ko,inside,ki,gain):
    def project(row):
        x,y,z,t = row
        return x,y,z+gain*t
    a,d,g = project(out)
    b,e,h = [-v for v in project(inside)]
    c,f,i = [x-y for x,y in zip(project(ko),project(ki),strict=True)]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    left,right = F('0.6207356933'),F('0.6207356935')
    lower,upper = slopes(left),slopes(F(4))
    high = slopes(right)
    print('s=0.6207356933, slopes 0 and 1', *lower)
    print('s=4, slopes 0 and 1', *upper)
    print('s=0.6207356935, slopes 0 and 1', *high)
    assert all(v.lo > 0 for v in lower) and all(v.hi < 0 for v in upper)
    assert high[0].lo > 0 > high[1].hi
    print('For each slope in [0,1] a growth exponent lies in (0.6207356933, 4).')
    print('For slope 1 a growth exponent lies in (0.6207356933, 0.6207356935).')
