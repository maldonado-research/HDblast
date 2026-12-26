"""Rational bounds for finite thermal channels in width.md. No fitting."""
from fractions import Fraction as Q
from math import factorial


def root(x,a,b):
    assert 0 < Q(a)**2 < x < Q(b)**2
    return Q(a),Q(b)


def exp_bounds(x):
    assert 0<x<2
    y=sum(x**n/factorial(n) for n in range(23))
    return y,y+8*x**23/factorial(23)


def main():
    e=Q(9,5)
    al,ah=root(1+e**2,'2.05912602','2.05912604')
    bl,bh=root(1+e**2-8/e**2,'1.33073821','1.33073822')
    gl,gh=3*al/e-e/al,3*ah/e-e/ah
    sl,sh=(al-bh)/(2*e),(ah-bl)/(2*e)
    assert gl>8*sh
    for t in (Q('.52'),Q('.62'),Q('.697')):
        lo=gl/(8+(gh/sl-8)*exp_bounds(gh*t)[1])
        hi=gh/(8+(gl/sh-8)*exp_bounds(gl*t)[0])
        assert lo>0 and 16*hi<gl
        current=lo*(gl-8*lo)
        assert current>Q('.14')
        if t==Q('.62'):
            assert current>Q('.157')
    # Both ramps, using pi < 22/7 and sin x <= x.
    d=Q('.0027881')
    for dt,duration in ((Q('.020'),Q('.16')),(Q('.017'),Q('.124'))):
        assert d*(Q(22,7)*dt/duration)**4<Q('.00010')
    f=Q('.14')/4484
    assert Q('.3')**3*f**2>Q('.00029')**3
    gap=Q('.14')*Q('.00019')
    assert gap>Q('.000026') and e*gap/(3*ah)>Q('.0000077')
    assert gap*Q('.037')>Q('.00000098')
    # Plateau, tail of the conditional second moment.
    f=Q('.157')/4484
    w=Q('.225')
    assert 9*2*d<w**2
    assert f/(2*w)<Q('.0027877') and f/(2*w)<1-d
    assert f**2/(12*w**2)>Q('.000000002')
    print('Thermal momentum and angular variance bounds passed.')


def sharp(n):
    """Numerical control, separate from the rational inequalities."""
    from math import fsum,sqrt
    f,d=.157/4484,.00278787984464

    def deficit(q):
        return 1-sqrt(1-q**(2/3))

    def average(q0,fn):
        return fsum((1 if i in (0,n) else 2 if i%2==0 else 4)*
                    fn(deficit(q0+f*i/n)) for i in range(n+1))/(3*n)

    middle=(2*d-d*d)**1.5
    left,right=middle-f,middle
    for _ in range(48):
        q0=(left+right)/2
        if average(q0,lambda x:x)<d:
            left=q0
        else:
            right=q0
    assert abs(average(q0,lambda x:x)-d)<1e-14
    variance=average(q0,lambda x:(x-d)**2)
    rank=average(q0,lambda x:(x-d)**2/((1-x)*(1-d)))
    assert 2e-9<variance<rank<2.1e-9
    return deficit(q0),deficit(q0+f),variance,rank


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
    fine=sharp(512)
    assert max(abs(a/b-1) for a,b in zip(fine,sharp(256),strict=True))<1e-9
    print('Optimizing band, variance, normalized determinant',*fine)
