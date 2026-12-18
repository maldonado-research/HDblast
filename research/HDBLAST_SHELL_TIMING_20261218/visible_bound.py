"""Rational certificate for the one-burst visible optimum. Standard library only.

Run python3 -I -B visible_bound.py. See visible_bound.md for the bounds.
"""
from fractions import Fraction as F
from math import factorial, isqrt

S = 10**26
WEIGHTS = (751, 3577, 1323, 2989, 2989, 1323, 3577, 751)
TOTAL = sum(WEIGHTS)


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


class I:
    """Closed interval in units of 1/S, rounded out at each operation."""
    __slots__ = ('l', 'u')

    def __init__(self, l, u):
        self.l, self.u = l, u

    def __neg__(self):
        return I(-self.u, -self.l)

    def __add__(self, other):
        b = box(other)
        return I(self.l+b.l, self.u+b.u)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, int):
            if other >= 0:
                return I(self.l*other, self.u*other)
            return -self * (-other)
        b = box(other)
        products = self.l*b.l, self.l*b.u, self.u*b.l, self.u*b.u
        return I(min(products)//S, -((-max(products))//S))

    __rmul__ = __mul__

    def inv(self):
        check(self.l > 0, 'nonpositive denominator')
        return I(S*S//self.u, -((-S*S)//self.l))

    def __truediv__(self, other):
        if isinstance(other, int) and other > 0:
            return I(self.l//other, -((-self.u)//other))
        return self*box(other).inv()

    def __rtruediv__(self, other):
        return self.inv()*other

    def root(self):
        check(self.l > 0, 'nonpositive square root')
        return I(isqrt(S*self.l), 1+isqrt(S*self.u-1))

    def grow(self, radius):
        return I(self.l-radius, self.u+radius)


def box(x):
    if isinstance(x, I):
        return x
    return I((x*S)//1, -((-x*S)//1))


def interval(lo, hi):
    check(lo <= hi, 'reversed bounds')
    return I(box(lo).l, box(hi).u)


def decimal(k, places):
    sign = '-' if k < 0 else ''
    integer, fraction = divmod(abs(k), 10**places)
    return f'{sign}{integer}.{fraction:0{places}d}'


def show(name, b, places=18):
    unit = S//10**places
    print(name, decimal(b.l//unit, places), decimal(-((-b.u)//unit), places))


C, LEFT = box(F(9,8)), box(F(1,6))
T0 = F(1,6)
T1 = F(1,2)
CENTER = F('2.26522182558')
RLOW = F('2.26522182557')
RHIGH = F('2.26522182559')


def verify_constants():
    # Min and max of H^2 are 15/64 and 33/64.
    c = F(9,8)
    check((F(8,5)-c)**2 < F(15,64) and F(33,64) < (2-c)**2,
          '2 < Y < 2.5')
    # Analyticity on complex disks about any integration point.
    r, y = F(1,32), F(5,2)
    z = F(1,2)+r
    qmin = c*c-1-1/(16*c)
    v = c+y*z**4
    slope = 2*z + 8*y*v*z**3
    check(qmin-r*slope > F(1,20), 'right half-plane for Q')
    # sqrt(20) < 4.5
    check(v*z**4*20*F(9,2) < 10, 'first parameter derivative bound')
    check(z**8*(3*v*v*400+20)*F(9,2) < 100, 'second parameter derivative bound')
    for k in range(8):
        check(sum(w*F(j,7)**k for j,w in enumerate(WEIGHTS)) == F(TOTAL,k+1),
              'quadrature moment')
    check(min(WEIGHTS)>0, 'positive quadrature weights')
    check(4**43*S < factorial(43), 'Taylor remainder')


def elementary(eta):
    """Enclose exp(-2 eta), cos(4 eta), sin(4 eta) by scalar Taylor series."""
    # Use the midpoint and the unit Lipschitz constants to avoid dependency
    # in the Taylor expansion. The integration length can vanish at p=1/6.
    lo, hi = max(0, eta.l), min(S, eta.u)
    check(lo <= hi, 'eta enclosure')
    m = (lo+hi)//2
    radius = hi-m
    z = I(m,m)
    term_exp = term_trig = box(1)
    exponential = cosine = box(1)
    sine = box(0)
    for j in range(1,43):
        term_exp = term_exp*(-2*z)/j
        term_trig = term_trig*(4*z)/j
        exponential += term_exp
        if j % 2:
            sine += term_trig if j%4 == 1 else -term_trig
        else:
            cosine += term_trig if j%4 == 0 else -term_trig
    return (exponential.grow(2*radius+1),
            cosine.grow(4*radius+1), sine.grow(4*radius+1))


def integrands(t, Y):
    """f, partial_Y f, partial_YY f, partial_t f."""
    t2 = t*t
    t4 = t2*t2
    v = C+Y*t4
    q = v*v-1-t2
    f = q.root().inv()
    cube = f*f*f
    fy = -v*t4*cube
    fyy = t4*t4*cube*(3*v*v*f*f-1)
    ft = (t-4*Y*v*t2*t)*cube
    return f, fy, fyy, ft


def integrals(p, Y, panels):
    """Positive weighted integration with a Cauchy tail on each panel."""
    length = p-LEFT
    sums = [box(0),box(0),box(0)]
    for j in range(7*panels+1):
        t = LEFT+length*j/(7*panels)
        v = integrands(t,Y)
        weight = WEIGHTS[j%7]
        if j%7 == 0 and 0 < j < 7*panels:
            weight *= 2
        for k in range(3):
            sums[k] += v[k]*weight
    ratio = F(16,3*panels)
    check(ratio < 1, 'Taylor radius')
    err = F(2,3)*ratio**8/(1-ratio)
    return [(val*length/(panels*TOTAL)).grow(box(M*err).u)
            for val,M in zip(sums,(5,10,100))]


def evaluate(p, panels):
    """Visible density and its first two derivatives in p=1/b."""
    p2 = p*p
    h = (C*C-1-p2+8*p2*p2).root()
    hp = p*(16*p2-1)/h
    hpp = (48*p2-1-hp*hp)/h
    y = 4/(C+h)
    yp = -y*hp/(C+h)
    ypp = -(2*yp*hp+y*hpp)/(C+h)
    eta, ay, ayy = integrals(p,y,panels)
    f,fy,_,ft = integrands(p,y)
    ep = f+ay*yp
    epp = ft+2*fy*yp+ayy*yp*yp+ay*ypp
    e,c,s = elementary(eta)
    value = (1-e*c)/2
    first = e*(c+2*s)
    second = e*(6*c-8*s)
    return (y*value/1296,
            (yp*value+y*first*ep)/1296,
            (ypp*value+2*yp*first*ep+y*(second*ep*ep+first*epp))/1296)


def prove_region(lo, hi, order, sign):
    # A subdivision is certified only when the entire interval has the sign.
    test = interval(lo,hi)
    if hi-lo <= F(1,50):
        val = sign*evaluate(test,16)[order]
        if val.l > 0:
            return 1, val.l
    check(hi-lo > F(1,10000), 'insufficient subdivision precision')
    m = (lo+hi)/2
    a,b = prove_region(lo,m,order,sign)
    c,d = prove_region(m,hi,order,sign)
    return a+c,min(b,d)


def main():
    verify_constants()
    p1,p2 = F('.43'), F('.45')
    check(p1 < 1/RHIGH < 1/CENTER < 1/RLOW < p2, 'root neighborhood')
    for label, bounds in [
        ('increasing', (T0,p1,1,1)), ('concave', (p1,p2,2,-1)),
        ('decreasing', (p2,T1,1,-1))]:
        count, margin = prove_region(*bounds)
        print(label, count, 'intervals, signed derivative at least',
              decimal(margin//(S//10**8),8))
    dlo = evaluate(box(1/RLOW),512)[1]
    dhi = evaluate(box(1/RHIGH),512)[1]
    check(dlo.u < 0 < dhi.l, 'turning point bracket')
    show('Derivative in p at lower b',dlo)
    show('Derivative in p at upper b',dhi)
    show('Unique optimal radius',interval(RLOW,RHIGH),11)
    value, derivative, _ = evaluate(box(1/CENTER),1024)
    error = (interval(1/RHIGH,1/RLOW)-box(1/CENTER))*derivative
    # Concavity bounds the maximum from above by the tangent at CENTER.
    peak = I(value.l,value.u+error.u)
    check(box(F('.001074636593724281')).u <= peak.l and
          peak.u <= box(F('.001074636593724282')).l, 'peak bounds')
    show('Peak visible density',peak)
    v = evaluate(box(F(1,1)/F('2.265')),256)[0]
    ref = evaluate(box(F(1,4)),256)[0]
    ratio = v/ref
    show('Visible density ratio at 2.265 versus 4',ratio,11)
    check(box(F('2.46695320258')).u <= ratio.l and
          ratio.u <= box(F('2.46695320260')).l, 'ratio bounds')
    check(ratio.l > box(F('2.46695')).u, 'strict sorting')
    print('All rational interval checks passed.')


if __name__ == '__main__':
    main()
