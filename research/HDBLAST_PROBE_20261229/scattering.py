"""Check forward and inverse stimulated transitions and singlet factors."""
from fractions import Fraction as F
from math import comb
import csv
from pathlib import Path

root=Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Keep assertions enabled')


def cartesian(j):
    # (sum_i a_i^dagger a_i^dagger)^j, with common j! removed
    weight=forward=backward=0
    for a in range(j+1):
        for b in range(j-a+1):
            for c in range(j-a-b+1):
                d=j-a-b-c
                w=comb(2*a,a)*comb(2*b,b)*comb(2*c,c)*comb(2*d,d)
                weight+=w
                forward+=w*(2*a)*(2*b)
                backward+=w*(2*a+1)*(2*b+1)
    t=2*j
    assert F(18*forward,weight)==F(3,4)*t*(t-2)
    assert F(18*backward,weight)==F(3,4)*(t+4)*(t+6)


def read(name):
    with (root/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def check():
    for j in range(33):
        cartesian(j)
    for z in (F(1,8),F(1,2),F(99,100)):
        x,y,w=[z**n/(1-z**n) for n in (1,2,3)]
        # Unsummed product Gibbs modes. Do not apply singlet factors here.
        assert y*y*(1+x)*(1+w)==(1+y)**2*x*w
    means={(r['run'],r['stage']):r for r in read('witness')}
    cases=read('correlations')
    tags=('three','adapt','large','full')
    assert len(cases)==16
    assert {(r['run'],r['stage']) for r in cases}=={
        (f'B10b{b}_{t}_150',s) for b in (0,1) for t in tags for s in ('ground','pulse')}
    for r in cases:
        name,stage=r['run'],r['stage']
        val=lambda k:F(r[k])
        for k in 'XYZ':
            assert abs(val(k)-F(means[name,stage][k]))<F(1,10**10)
        assert abs(val('p0')-1-val('X')-val('Z')-val('m0'))<F(1,10**10)
        for a in ('p','m'):
            assert val(a+'0')*val(a+'2')>=val(a+'1')**2
        f=F(3,4)*(val('p2')-2*val('p1'))
        b=F(3,4)*(val('m2')+10*val('m1')+24*val('m0'))
        assert abs(f-val('forward'))<F(1,10**9) and abs(b-val('reverse'))<F(1,10**9)
        x,y,z=[val(k) for k in 'XYZ']
        assert abs(18*((1+x)*y*y*(1+z)-x*(1+y)**2*z)-val('product_thermal'))<F(1,10**10)
        assert val('cross_re')**2+val('cross_im')**2<=f*b
        assert abs(val('odd')-f-b-2*val('cross_re'))<F(1,10**10)
        assert f>0 and b>0
        assert (f>b)==(stage=='pulse' and name.startswith('B10b1'))
        print(name,stage,'forward, inverse, net, odd after dephasing, odd',
              *(round(float(y),7) for y in (f,b,f-b,f+b,val('odd'))))


def finite():
    from math import isqrt,factorial,sqrt
    from collections import defaultdict
    data=defaultdict(list)
    for row in read('sectors'):
        data[row['run'],row['stage']].append(row)
    assert len(data)==12
    for (run,stage),rows in data.items():
        assert [int(v['N']) for v in rows]==list(range(4,21,2))
        floor=F(0)
        total=F(0)
        for r in rows:
            n=int(r['N'])
            u=6*(n-3)
            v=4*(n-2)
            assert int(r['omega2'])==u+v==10*n-26
            p,q,c=[F(r[x]) for x in ('pp','qq','c')]
            assert p>0 and q>0 and p*q>=c*c
            total+=p+q
            d=(u*p+v*q)/(u+v)
            assert abs(d-F(r['deph']))<F(1,10**13)
            assert abs(float(d)+2*sqrt(u*v)*float(c)/(u+v)-float(r['amp']))<1.e-13
            base=10**20
            mix=F(isqrt(u*v*base**2)+(1 if c<0 else 0),base)
            a=d+2*mix*c/(u+v)
            assert a>0
            # Use the upper Taylor bound for cos(2 omega theta) through degree 32.
            z=F(9,100)*(u+v)
            assert z<16
            lo=sum((-1)**(j+1)*z**j/factorial(2*j) for j in range(1,17))/2
            assert 0<lo<=1
            floor+=a*lo
        assert total<1 and floor>F(22,1000)
        print(run,stage,'odd probability lower bound at area 0.15',int(10**8*floor)/1.e8)


if __name__=='__main__':
    check()
    finite()
