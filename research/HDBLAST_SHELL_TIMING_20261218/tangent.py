"""Exact tangent and single-burst comparison. Run python3 -I -B tangent.py."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace

v = SimpleNamespace(**run_path(str(Path(__file__).with_name("visible_bound.py"))))


def geometry(p, panels):
    """Y, eta, and their derivatives in inverse radius p."""
    p2 = p*p
    h = (v.C*v.C-1-p2+8*p2*p2).root()
    hp = p*(16*p2-1)/h
    hpp = (48*p2-1-hp*hp)/h
    y = 4/(v.C+h)
    yp = -y*hp/(v.C+h)
    ypp = -(2*yp*hp+y*hpp)/(v.C+h)
    eta, ay, ayy = v.integrals(p,y,panels)
    f,fy,_,ft = v.integrands(p,y)
    ep = f+ay*yp
    epp = ft+2*fy*yp+ayy*yp*yp+ay*ypp
    return y,yp,ypp,eta,ep,epp


def tangent():
    """Enclose the exact tangent over the certified optimum interval."""
    pstar = v.interval(1/v.RHIGH,1/v.RLOW)
    t = geometry(pstar,256)[3]
    e,c,s = v.elementary(t)
    beta = e*(c+2*s)
    alpha = (1-e*c)/2-t*beta
    v.check(v.S//2 < t.l and t.u < 3*v.S//4, 'contact in first oscillation')
    v.check(0 < alpha.l and 0 < beta.l < beta.u < v.S, 'positive coefficients')
    v.check((alpha+3*beta/4).l > 5*v.S//8, 'large time separation')
    x = F(3,2)
    v.check(1+x+x*x/2+x**3/6 > 4, 'exponential tail')
    return t,alpha,beta


def derivatives(p,alpha,beta):
    y,yp,ypp,t,tp,tpp = geometry(p,16)
    value = alpha+beta*t
    first = yp*value+y*beta*tp
    second = ypp*value+beta*(2*yp*tp+y*tpp)
    return first/1296, second/1296


def region(lo,hi,alpha,beta,order,sign):
    if hi-lo <= F(1,50):
        test = sign*derivatives(v.interval(lo,hi),alpha,beta)[order-1]
        if test.l > 0:
            return 1, test.l
    v.check(hi-lo > F(1,10000), 'inconclusive derivative enclosure')
    mid = (lo+hi)/2
    a,b = region(lo,mid,alpha,beta,order,sign)
    c,d = region(mid,hi,alpha,beta,order,sign)
    return a+c, min(b,d)


def main():
    v.main()
    print('Tangent comparison')
    t,alpha,beta = tangent()
    for name,x in [('t_star',t),('alpha',alpha),('beta',beta)]:
        v.show(name,x,12)
    l,r = F('.43'), F('.45')
    v.check(l < 1/v.RHIGH < 1/v.RLOW < r, 'stationary point in concave region')
    for name,lo,hi,order,sign in (
            ('L increasing',v.T0,l,1,1),
            ('L concave',l,r,2,-1),
            ('L decreasing',r,v.T1,1,-1)):
        count,margin = region(lo,hi,alpha,beta,order,sign)
        print(name,count,'intervals, signed derivative at least',
              v.decimal(margin//(v.S//10**9),9))
    print('Tangent bounds and surrogate derivative signs passed.')


if __name__ == '__main__':
    main()
