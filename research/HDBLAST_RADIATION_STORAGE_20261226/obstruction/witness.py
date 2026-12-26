"""Rational witnesses for history B. Python 3.12 standard library."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise SystemExit('Enable assertions.')

def exp_bounds(x):
    assert 0<x<13
    value = sum(x**k/factorial(k) for k in range(41))
    return value,value+2*x**41/factorial(41)


def trig(x):
    # Taylor through degree 29. Allow for the input error in x.
    assert 0<x<5
    tol = Q(5**30,factorial(30))+Q('2e-15')
    sn = sum((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(15))
    cs = sum((-1)**k*x**(2*k)/factorial(2*k) for k in range(15))
    return sn-tol,sn+tol,cs-tol,cs+tol


def tilt(s):
    # Only B's first copy contributes. It is still on its rising ramp.
    lag = Q('.005')
    t = s-Q('.58')
    assert 0<t<Q('.08')
    zl,zh = exp_bounds(t/lag)
    zl,zh = 1/zh,1/zl
    pi = Q('3.141592653589793')
    x = pi*t/Q('.08')
    low,high = 3*(1-zh),3*(1-zl)
    drive = 3
    for i,coefficient in ((1,-4),(2,1)):
        sl,sh,cl,ch = trig(x*i)
        drive += min(coefficient*cl,coefficient*ch)
        k = i*pi/16
        # The derivative in k of (cos(x)-z+k sin(x))/(1+k^2)
        # has magnitude less than 4 for k in [0,.4] and 0<=z<=1.
        a = (cl-zh+k*sl)/(1+k*k)-Q('4e-15')
        b = (ch-zl+k*sh)/(1+k*k)+Q('4e-15')
        low += min(coefficient*a,coefficient*b)
        high += max(coefficient*a,coefficient*b)
    assert 0<low<high<8
    scale = Q('.003')/8
    return scale*low,scale*high,scale*(drive-high)/lag


def geometry():
    e = Q('1.8')
    a,b = Q('2.0591260281'),Q('2.0591260283')
    assert a*a<1+e*e<b*b
    g,h = Q('2.557719437'),Q('2.557719439')
    assert g<3*a/e-e/a<3*b/e-e/b<h
    m,n = Q('.202329947'),Q('.202329949')
    assert 0<b-2*e*n<a-2*e*m
    assert (b-2*e*n)**2<1+e*e-8/e**2<(a-2*e*m)**2
    return g,h,m,n


def state(s):
    g,h,m,n = geometry()
    u = s-Q('.05')
    sl = g/(8+(h/m-8)*exp_bounds(h*u)[1])
    sh = h/(8+(g/n-8)*exp_bounds(g*u)[0])
    assert 0<sl<sh<g/16
    assert 3*g/2-4*sh>3
    return sl,sh,h


def width_below(s,upper):
    sl,sh,h = state(s)
    assert (Q('1.01')*sh*(h-8*sl)/800)**2 < upper**2*(sl/Q('.10278215'))**5


def feed():
    s = Q('.6425')
    width = Q('.00030481')
    width_below(s,width)
    a,b,speed = tilt(s)
    assert speed>0
    assert (3*(1-b)*speed)**2*a*(2-a)>(Q('44.43')*width)**2
    for T,x,ppm in [(Q('.0001'),Q('.06'),136),(Q('.00016'),Q('.083'),431)]:
        assert 1-x**3>Q('.999')**3
        upper = x*x+(1+(x/Q('.999'))**2)/24
        lower = T*(Q('44.43')+3*x/8)*x*x/upper-x**3
        assert lower>Q(ppm,10**6)
        print('T',T,'removal per target power at age .6425 exceeds',ppm,'ppm')


def tv():
    s = Q('.643')
    state(s)
    offset = Q('1e-8')
    right = Q('.000259353')
    a,_,_ = tilt(s)
    assert (a*(2-a))**3>(right-offset)**2
    rows = [('.0001','.000255288','.00095','.09831','.99968',45),
            ('.00016','.000252849','.00304','.14487','.99898',144)]
    for T,left,v,x,y,ppm in rows:
        T,left,v,x,y = map(Q,(T,left,v,x,y))
        t = s-3*T
        width = Q('.0003051')
        width_below(t,width)
        _,b,_ = tilt(t)
        assert (b*(2-b))**3<(left-offset)**2
        assert x**3>v and y**3<1-v
        assert width*(v+(x+1-y)/8)<right-left
        assert v/(1+exp_bounds(Q(3))[1])>Q(ppm,10**6)
        print('T',T,'larger angular TV error at ages',t,'and',s,'exceeds',ppm,'ppm')


if __name__=='__main__':
    feed()
    tv()
