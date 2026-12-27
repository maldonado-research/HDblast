"""Uniform stationary existence checks. Python 3.12, no external packages."""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Enable assertions")

lo_pi, hi_pi = F('3.1415926'), F('3.1415927')
fmin, fmax = F('.00005'), F('.00021')
N, Ml, Mh = 1300000, 92000, 123000
low, high = F("1.06"), F("1.40")
temp = 1020000
I = F("24.88")
eps = F("1e-8")
unit = 10**12

def up(x):
    return F(-(-x*unit//1), unit)

def down(x):
    return -up(-x)

def sqrtlo(x):
    return F(isqrt(int(x*unit**2)), unit)

def exp_lo(x):
    return sum(x**i/factorial(i) for i in range(26))

def sin_bounds(l,h):
    # 0 <= l <= h <= pi/2
    assert 0 <= l <= h <= hi_pi/2
    def term(x,k):
        return (-1)**k*x**(2*k+1)/factorial(2*k+1)
    return down(sum(term(l,k) for k in range(8))),up(sum(term(h,k) for k in range(9)))

def setup():
    e=F('1.8')
    A=sqrtlo(1+e*e)
    a=A+F(1,unit)
    g,G=3*A/e-e/A,3*a/e-e/a
    d=sqrtlo(1+e*e-8/e**2)
    Si,SI=(A-d-F(1,unit))/(2*e),(a-d)/(2*e)
    assert g/SI>8 and G<F("2.56")
    x=G*F('.47')
    y=g*F('.05')
    assert x < 2
    s0=g/(8+(G/Si-8)*(exp_lo(x)+2*x**26/factorial(26)))
    s1=G/(8+(g/SI-8)*exp_lo(y))
    sl,sh=F('.109'),F('.1927')
    assert sl<s0<s1<sh
    ref=F('.10278215')
    def width2(s,g):
        return (F('1.01')*s*(g-8*s)/800)**2/(s/ref)**5
    assert width2(sh,g)>fmin**2 and width2(sl,G)<fmax**2
    assert (eps+F('1.25')*fmax)**2 < F('.0042')**3
    assert F('.0042')/(1+sqrtlo(F('.9958'))) < F('.0022')
    chi=e*(G-8*sl)/(6*(A-2*e*sh))
    u=F('.9985')
    assert 1-chi*F('.0022')-F(2,3)*F('.00023')*(G-8*sl) > u
    assert sl*u/ref > F('1.02')**2 and sh/ref<F('1.41')**2
    assert u**5>F('.996')**2
    M3=(e*10**6)**3*ref*F("1.01")/800
    assert (M3*low*(g-8*sh))**2*u**3>Ml**6
    assert M3*high*(G-8*sl)<Mh**3
    assert low**2>F('1.039')**3 and low**2<F('1.040')**3
    assert high**2>F('1.251')**3
    assert (high*fmax)**2<F('.0045')**3
    # Target D scaled by half of f^(2/3). Jensen upper, earlier G moment lower.
    assert (F('.625')+eps/fmin)**2<F('.732')**3
    assert 2*F('.732')/(1+sqrtlo(F('.9958')))<F('.734')
    print('Surface bounds: 0.109 < Sigma < 0.1927, U/Sigma > .9985, 92000 < M < 123000')

def moment(p):
    x,y=lo_pi*p/8,hi_pi*p/8
    l,h=sin_bounds(x,y)
    return lo_pi/8/h,hi_pi/8/l

def beam():
    A,a=moment(F(1))
    B,b=moment(F(5,3))
    _,c=moment(F(7,3))
    assert F('1.0261')<A<a<F('1.0262')
    assert F('.645')<B<b<F('.6451')
    assert c<F('.496')
    # h<=.0005 when q>=eps. The x_n of n>N is above the threshold.
    assert (F("1.8")*temp*F(".0005"))**3*eps>1
    upper=F('1.00021')
    lower=F('.9824')
    assert F('.99979')*F('.9827')>lower
    # h unrestricted, use x_n >= .8 nh and monotonicity above four.
    assert F('.8')**(-5)+F('.8')**(-4)*5*5/I<6
    t0=eps/(low*fmin)
    assert t0<F('.00019')
    # Tail of retained degrees using a decreasing right tail of F4+h² F2.
    tail0,tail1=F(0),F(0)
    prev=F(0)
    for t,r,peak in [(F(1),F('10.56'),F(1)),(F('1.25'),F('9.80'),F('1.17')),
                     (F('1.5'),F('9.22'),F('1.32')),(F(2),F('8.38'),F('1.59'))]:
        assert (N**3 > Mh**3*t*r**3) and peak**3>=t**2
        # The first term costs at most .0005*6. Later cells lie below the integral.
        weight=(r**4+4*r**3+12*r**2+24*r+24+F('.0005')**2*(r*r+2*r+2))
        omitted=(weight/(exp_lo(r)-1)+F('.003'))/I
        lost=up(omitted)*(t-prev)/(1+prev**8)
        tail0+=lost
        tail1+=lost*(F('.6') if t==1 else peak)
        prev=t
    # Integrate only through t=2 for the lower bounds.
    m0=down(lower*(A-t0-F(1,7*2**7))-tail0)
    m1=down(lower*(B-t0-F(3,19*2**6))-tail1)
    upper0=up(upper*a+6*t0)
    upper1=up(upper*(b+F('.0045')*c)+6*t0*F('.004'))
    assert eps**2<F('.000005')**3 and t0**2*F('1.000005')**3<F('.004')**3
    print('Power limits',float(m0),float(upper0),'normal deficit numerator',float(m1),float(upper1))
    assert m0>F('.975') and upper0<F('1.028') and upper1<F('.648')
    assert F('1.040')*upper1/m0<F('.7023')
    assert F('1.251')*m1/upper0>F('.734')
    assert F('1.01')*low*F('.996')*m0>1
    t=F('1.18')
    assert t*low>F('1.25')+eps/fmin
    wing=F(0)
    for i in range(1,33):
        v=t+F(i,100)
        wing+=down((lower-F('.047'))/(1+v**8))/100
    assert (F('9.22')**4+4*F('9.22')**3+12*F('9.22')**2+24*F('9.22')+25)/(exp_lo(F('9.22'))-1)/I+F('.003')/I<F('.047')
    assert wing/upper0>F('.024')
    assert upper*(high/2)**7/(7*m0)<F('.013')
    print('Fraction beyond old support >',float(wing/upper0),'beyond 2 f < .013')

def store():
    # M bins p=n/M, u=omega/omega_c. Round pole positions outwards.
    poles=[]
    for j in range(1,12,2):
        l,h=sin_bounds(j*lo_pi/24,j*hi_pi/24)
        a,b=sin_bounds((12-j)*lo_pi/24,(12-j)*hi_pi/24)
        poles.extend([(l,h,a,b),(l,h,-b,-a)])
    bins=[]
    for i in range(128):
        u=F(i,32)
        phi=0
        for l,h,a,b in poles:
            sep=max(0,a-u-F(1,32),u-b)
            phi+=up(h/(l*l+sep*sep))
        bins.append((u,phi/32))
    assert 6*hi_pi<19
    bins.append((F(4),F(19)))
    total=0
    for k in range(15*16):
        p=F(k,16)
        g0=max(0,p-F(1,Ml))
        g1=p+F(1,16)
        cost=0
        for u,weight in bins:
            x=g0*u
            # Lower bound (exp(x)-1)/x, Horner without floating point.
            den=F(1)
            for i in range(11,1,-1):
                den=1+x*den/i
            cost+=up(weight/den)
        total+=up(g1**2*(F(1,16)+F(1,Ml))*cost)
    assert 15*Ml>N
    assert total<1642
    # Allocation beta at the hot input in either implementation.
    selector=3*total/(I*temp)
    loop=F('2.45e-8')*F('1.00021')*F('1.0262')+6*F('.00019')*F('.00048')
    print('Weighted selector sum <',float(total),'total B/J <',float((selector+loop)/F('.975')))
    assert (selector+loop)/F('.975')<F('.000201')<F('.00023')<F('.00024347')

def all_degrees():
    # Sharper lower bound with no harmonic truncation or cascade.
    lower = F('.99979')*(F('1.0261')-F('.00019')-F(1,7*2**7))
    m = F('1.024')
    q = F('1.11')
    assert lower>m and q**2<F('1.073')**3
    assert F('1.073')*F('.648')/m < F('.7023')
    cap = 1/(F('1.01')*q*F('.996')*m)
    a = F('.915')
    assert a**24 < 1-cap
    factor = (1-a)/(1-a**24)
    assert F('.037')**3 < q*fmin and exp_lo(F('3.4'))*F('.037')>1
    top = 0
    for k in range(0,24,2):
        j = min(k+1,23-k)
        c = 1/sin_bounds(j*lo_pi/24,j*hi_pi/24)[0]
        if k==0:
            # 1/(Theta*r**2) = e**2 Theta / M**2.
            top += c*factor*F('1.8')**2*1410000/(2*Ml**2)
        else:
            top += c*(F('3.4') if k==2 else F(1,k-2))/temp
    top += F(19,temp)
    def Imax(p):
        return factorial(p)*(sum(F(1,k**(p+1)) for k in range(1,41))+F(1,p*40**p))
    coef = Imax(3)+4*Imax(2)/Ml+4*Imax(1)/Ml**2
    bound = 3*coef*top/(m*I)
    print('All-degree reciprocal filter B/J below',float(bound))
    assert coef<F('6.50') and bound<F('.000176')

if __name__=='__main__':
    setup()
    beam()
    store()
    all_degrees()
