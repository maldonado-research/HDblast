"""Rational checks for the finite angular band in ports.md. Python 3.12."""
from fractions import Fraction as Q
from math import factorial, isqrt

e, sigma_ref = Q(9,5), Q('.10278215')
margin = Q('1.01')
scale = 10**24


def root_bounds(x):
    """Outward square roots to a fixed rational grid."""
    k = isqrt(x.numerator*scale**2 // x.denominator)
    return Q(k,scale),Q(k+1,scale)


def exp_bounds(x):
    assert 0 <= x < 5
    p = sum(x**k/factorial(k) for k in range(43))
    err = 3**5*x**43/factorial(43)
    return Q(int(scale*p),scale),Q(int(scale*(p+err))+1,scale)


al,ah = root_bounds(1+e**2)
bl,bh = root_bounds(1+e**2-8/e**2)
gl,gh = 3*al/e-e/al,3*ah/e-e/ah
initial_low,initial_high = (al-bh)/(2*e),(ah-bl)/(2*e)


def source(s,capacity):
    """Bounds on surface density, (g-8 Sigma), lapse, and squared band width."""
    lo = gl/(8+(gh/initial_low-8)*exp_bounds(gh*s)[1])
    hi = gh/(8+(gl/initial_high-8)*exp_bounds(gl*s)[0])
    lo,hi = Q(int(scale*lo),scale),Q(int(scale*hi)+1,scale)
    hl,hh = gl-8*hi,gh-8*lo
    zl,zh = al-2*e*hi,ah-2*e*lo
    assert min(lo,hl,zl)>0
    common = (margin/capacity)**2*sigma_ref**5
    return lo,hi,hl,hh,zl,zh,common*hl**2/hi**3,common*hh**2/lo**3


def power_two_thirds(square):
    """Enclose x^(2/3) given its square x^2."""
    assert 0<square<1
    i,j = 0,scale
    while j-i>1:
        k = (i+j)//2
        if Q(k,scale)**3<square:
            i = k
        else:
            j = k
    return Q(i,scale),Q(j,scale)


def cone(s,capacity):
    """Bounds when the lower angular edge is zero, including after steering."""
    lo,hi,hl,hh,zl,zh,fl2,fh2 = source(s,capacity)
    x = power_two_thirds(fl2)[0]
    y = power_two_thirds(fh2)[1]
    assert 0<x<=y<Q('.036')
    # 1-sqrt(1-t) with t = f^(2/3) u^(2/3), averaged for uniform u.
    a = Q(1,2)
    dl,dh = Q(0),Q(0)
    for k in range(1,15):
        dl += 3*a*x**k/(2*k+3)
        dh += 3*a*y**k/(2*k+3)
        a *= Q(2*k-1,2*k+2)
    dh += y**15/(1-y)
    vl,vh = e*hl/(6*zh)*dl,e*hh/(6*zl)*dh
    assert 0<vl<vh<1
    return lo*vl,hi*vh,vl,vh


def rate_test(d,rate,b=bl):
    # |V'/J|, then |p_e'|. All bounds refer to time since launch.
    j = Q('.205')
    ratio = e/(6*b)*(rate+d*(Q('2.56')+2*e*j/b))
    assert ratio<Q('.043')
    assert j*(1+2*ratio)<Q('.223')


def verify():
    # The initial surface is on the regular branch, Sigma falls, f grows.
    assert Q('2.55')<gl<gh<Q('2.56') and bl>Q('1.33')
    assert initial_high<Q('.203') and gl>8*initial_high
    assert gh**2/32<Q('.205')
    assert max(gh,16*initial_high-gl)<Q('2.56')
    assert 3*gl/2-4*initial_high>0
    assert source(Q('.52'),4000)[1]<sigma_ref
    assert 800**2*(initial_high/sigma_ref)**5<4350**2
    print('For K=800 the entire hemisphere has power below 4350 at all ages.')
    # Uniform in 800 <= K <= 4000. Width is largest at K=800.
    peak = Q('.005')
    fmax = Q('.00065')
    assert source(Q('.8'),800)[-1]<fmax**2
    assert (peak*(2-peak))**3<Q('.001')**2
    d = Q('.0071')
    assert (Q('.001')+fmax)**2 < (d*(2-d))**3
    # |(delta h)'| <= delta 3 sqrt(3) pi/(4*0.124).
    assert peak**2*27*Q(22,7)**2/(16*Q('.124')**2)<Q('.165')**2
    assert fmax**2<Q('.00751')**3
    growth = 3*gh/2*Q('.00751')/(5*(1-d))
    assert growth<Q('.006')
    rate_test(d,growth)
    assert source(Q('.52'),800)[4]>Q('1.68')
    rate_test(d,Q('.165')+growth,Q('1.68'))
    # (g-8 Sigma)/b increases as Sigma falls and is bounded by g/A.
    assert 2*e*gh-8*al<0
    assert e*gh*d/(6*al)<Q('.0027')
    assert margin**2*(1-Q('.0027'))**5>1
    print('Band, storage, pressure and entropy bounds passed through s=0.80.')
    # Initial jump relative to a stationary vacuum prehistory.
    l,h,u,v,x,y,*_ = source(Q(0),800)
    pre_min,pre_max = e*l*u/(6*y),e*h*v/(6*x)
    assert Q('.04283426')<pre_min<pre_max<Q('.04283427')
    for cap,low,high,jump,late in (
        (800,'.0000160485','.0000160486','.08563643','1.43905864'),
        (4000,'.0000054877','.0000054878','.08565755','1.85734372'),
    ):
        launch_min,launch_max,*_ = cone(Q(0),cap)
        assert Q(low)<launch_min<launch_max<Q(high)
        assert Q(jump)<2*(pre_min-launch_max)<2*(pre_max-launch_min)<Q(jump)+Q('1e-8')
        if cap==4000:
            assert cap**2*((initial_low-launch_max)/sigma_ref)**5>4484**2
        print('K',cap,'initial pressure jump in',float(jump),float(Q(jump)+Q('1e-8')))
        # The late cone widens and the required frequency fraction crosses unity.
        left,right = Q(late),Q(late)+Q('2e-8')
        assert margin**2*(1-cone(left,cap)[3])**5>1
        assert margin**2*(1-cone(right,cap)[2])**5<1
        assert source(right,cap)[-1]<Q('.036')**3
        assert 1-Q('.036')>(1-Q('.019'))**2
        rate_test(Q('.019'),3*gh/2*Q('.036')/(5*Q('.981')))
        print('K',cap,'full band capacity reached between',float(left),'and',float(right))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    verify()
