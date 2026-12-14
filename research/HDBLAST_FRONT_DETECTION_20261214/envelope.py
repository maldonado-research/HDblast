"""Outer rounding of continuum bounds for unit squared-stress budget."""
from math import factorial as fact,isqrt,ceil
from fractions import Fraction as F

RHO=F(2,235)
AMIN=F('4.56')
AMAX=F('4.65')
PI_LO=F('3.14159')

def root_above(x):
    # Relative accuracy via rescaling by the reciprocal where needed.
    assert x>0
    if x<1:
        return 1/root_below(1/x)
    return root_below(x)+F(1,10**18)

def root_below(x):
    t=isqrt(int(10**36*x))
    assert t*t<=10**36*x<(t+1)**2
    return F(t,10**18)

def source_bound(design,p,m):
    # The factor N_p cancels exactly against source calibration.
    c=F(0)
    for k in (3,4):
        I=lambda j:design.norm2(p,j)
        poly=I(k)-6*I(k-1)+9*I(k-2)-4*I(k-3)
        assert poly>0
        c+=poly*design.time2(m+k-3)/AMAX**(3+2*k)
    return root_above(5/(2*PI_LO*c))

def point_bound(p,m,L,d,Q_N):
    assert 0<d<=F(1,1000) and F('.006')<=L<=F('.096')
    q=RHO+L-d
    u=1/q
    P=Q_N/(2*AMIN*root_below(AMIN)*(q-q**3/6))
    ans=[]
    for b,n in [(6,m),(7,m+1)]:
        S=3*root_above(AMIN)*AMIN**(2-b)*(AMAX*d)**n/fact(n)
        coeff=[3*u**3+5*u,3*u*u+4,2*u,F(1)]
        if b==7:
            coeff.insert(0,3*(1+u*u)**2)
        total=F(0)
        for j,a in enumerate(coeff):
            shape=(1+F(2+p,2*(p-j+1))*d/RHO)**j
            A=RHO*(2/RHO)**p*fact(p)/fact(p-j)*d**(p-j)*shape
            total+=a*(5+55000*d)*S*d*A/root_below(2*(p-j)+1)
        ans.append(P*total)
    return root_above(sum(v*v for v in ans))

def decimal_upper(v):
    # Five significant figures, rounded toward positive infinity.
    e=len(str(v.numerator))-len(str(v.denominator))
    if v<F(10)**e:
        e-=1
    k=ceil(v*F(10)**(4-e))
    assert 10000<=k<=100000 and F(str(k)+'e'+str(e-4))>=v
    return str(k)+'e'+str(e-4)

def run(design):
    rows=[]
    for p,m in [(12,6),(6,2)]:
        Q_N=source_bound(design,p,m)
        for duration in (6,36,66,96):
            L=F(duration,1000)
            prior=0
            for pm in [270,540,1000,10000,100000,1000000,10000000,100000000,1000000000]:
                d=F(pm,10**12)
                upper=point_bound(p,m,L,d,Q_N)
                assert upper>prior
                rows.append(dict(p=p,m=m,duration_milli=duration,depth_picorad=pm,
                                 norm_upper=decimal_upper(upper)))
                prior=upper
    return rows

def invisible(design):
    """Maximal guaranteed silent depth for each absolute level on a picoradian mesh."""
    rows=[]
    for p,m in [(12,6),(6,2)]:
        Q_N=source_bound(design,p,m)
        for duration in (6,36,66,96):
            L=F(duration,1000)
            for power in (3,5,7):
                level=F(1,10**power)
                below,above=0,10**9+1
                while above-below>1:
                    mid=(below+above)//2
                    bound=point_bound(p,m,L,F(mid,10**12),Q_N)
                    if bound<level:
                        below=mid
                    else:
                        above=mid
                assert below>0
                rows.append(dict(p=p,m=m,duration_milli=duration,level_power=power,
                                 depth_picorad=below,limited=int(below==10**9)))
    return rows
