"""Rational shell enclosures and conditional growth bounds from onset.md."""
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile
import runpy,json
from hashlib import sha256
if not __debug__: raise SystemExit("Keep assertions enabled")
folder=Path(__file__).resolve().parent.parent/'HDBLAST_PAIR_SOURCE_20261213'/'previous'
helper=folder/'excursion.py'
assert sha256(helper.read_bytes()).hexdigest() == 'b96698bf6e2b1bd4d838941c3817cfb2f9745a1fe3a6394fd5b833714e799314'
lib=runpy.run_path(str(helper))
D, bracket, advance, intersect, acceleration = [lib[n] for n in
    ('D', 'bracket', 'advance', 'intersect', 'acceleration')]
with ZipFile(folder/'inputs.zip') as ar:
    raw = ar.read('base/input.json')
assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
data=json.loads(raw)
lo,hi=452540941,452540942
t0,T,h0=20000,550000,1000
S=10**6
def bins(case):
    assert F('4.699') < F(case['first_state'][0]) < F('4.70')
    assert 5201350000 < case['B'] < 5201360000
    assert case['first_state'][2:4] == [0,0] and case['incident'][0] == [0,0]
    assert lo < data['rate'] < hi and F(data['mu']) < F('.28612')
    t=j=phi=u=(0,0)
    lower=[10*S]*((T-t0)//h0)
    upper=[0]*len(lower)
    hd=[0]*(T//h0)
    for tn,jn in case['incident'][1:]:
        tt,jj=bracket(tn),bracket(jn)
        h=tt[0]-t[1],tt[1]-t[0]
        assert h[0]>0
        inlet=min(j[0],jj[0]),max(j[1],jj[1])
        span=0,h[1]
        speeds=-168*D//1000,168*D//1000
        phis=intersect((-D//2500,D//2500),advance(phi,span,speeds))
        for _ in range(4):
            slopes=acceleration(speeds,phis,inlet)
            speeds=intersect(speeds,advance(u,span,slopes))
            phis=intersect(phis,advance(phi,span,speeds))
        # Conformal eta lies in [lo*t,hi*tt/.9999]
        left=t[0]*lo//(h0*D)-t0//h0
        right=tt[1]*hi*10000//(h0*D*9999)-t0//h0
        l,r=phis
        b = (lib['coupling'](max(abs(l), abs(r)))[0], lib['coupling'](max(0, l, -r))[1])
        bu=lib['product'](b,speeds)
        hcap=14*S//100 + lib['ceil'](S*(max(map(abs,inlet))**2+max(abs(inlet[0]-bu[1]),abs(inlet[1]-bu[0]))**2),D**2)
        for i in range(max(0,left+t0//h0),min(len(hd),right+t0//h0+1)):
            hd[i]=max(hcap,hd[i])
        if right>=0:
            assert speeds[0]>0
            gl=speeds[0]*9999*5201350000*S//(10000*hi*D)
            gu=lib['ceil'](speeds[1]*5201360000*S,lo*D)
            for i in range(max(0,left),min(len(lower),right+1)):
                lower[i]=min(lower[i],gl)
                upper[i]=max(upper[i],gu)
        if tt[0]*lo>T*D: break
        u=intersect(speeds,advance(u,h,slopes))
        phi=intersect(phis,advance(phi,h,speeds))
        t,j=tt,jj
    else: raise AssertionError
    assert min(lower)>69000 and max(upper)<1931000 and min(hd)>0
    past=0
    for a,b in zip(lower,upper):
        past=max(past,b)
        assert a<=b and 4*a>3*past
    assert min(lower[(300000-t0)//h0:])>1350000
    return lower,upper,hd


c0,c1=F('5.63e-9')/4,F('5.65e-9')/4
U0,X0=F('2.2e-18'),F('1.23e-15')
M,rho,a=F('1.45'),F('.436'),F('.562')


def margins():
    assert c0 < 3/(F('4.70')*hi) < 3/(F('4.699')*lo) < c1
    assert T < F('.002')*lo
    # Each magnetic vector and Z/G are inside the cone of half-angle arcsin(.215).
    drift=4*c1*t0**2*F('6e-19')/2
    seed=F('3.16e-18')
    assert seed**2 < F('1e-35') < F('3.17e-18')**2
    assert (1+F('.0012')/500)*drift < F('.215')*seed
    assert F('3.17e-18')+drift < F('3.85e-18')
    assert 500*seed*(1-F('.215')) > X0
    assert (1-F('.215')**2) > F('.976')**2
    assert (1-2*F('.215')**2)*seed*(1-F('.215'))>U0
    assert 1-2*F('.215')**2 > 1/M
    assert (1-F('.215')**2)*F('.3')**2 > F('.215')**2
    assert seed*(1-F('.215'))>F('2.4e-18')
    assert t0*F('3e-8') == F('.0006')
    assert 1/F('.976') + 2*F('.0006')*F('3.85e-18')/X0 < F('1.05')
    assert 1+F('.3')**2 < F('1.05')**2
    # Bound integral of the magnetic restoring term before and after t0.
    d=4*c1*t0*F('3.85e-18')
    assert d<F('4.36e-22') and 4*c1/F('.069')<F('1e-7')
    for scale,err in [(M,rho),(F('1.05'),F('.316'))]:
        assert F('.3000001')*scale+F('1.01e-19')/X0 < err
    assert (1-rho)/M > F('.3889')
    assert (1-F('.316'))/F('1.05') > F('.651')
    assert (1+F('.3000001'))/F('.96')+F('1.01e-19')/(F('.96')*X0) < F('1.36')
    # Radial lower bound and angular barrier.
    assert F('.8')-F('1.25')*rho**2 > a
    assert U0**2*F('.96')*F('.069') > a*c1*(F('851')*F('3.85e-18'))**2
    k=F('1.05')
    assert M**2-1==k*k
    assert F('1.414')**2<2 and F('2.449')**2<6
    for s in (1,4):
        bound= -k*s/M+(s+2)/(2*M*F('1.414'))+rho*(5*s+2)/(2*F('2.449'))
        assert bound<F('.631') < M*k*a*F('.75')
    assert F('.75')*a*c0*F('1.35') > (M*F('1.94e-5'))**2
    assert F('.75')*a*c0*F('.069') > (M*F('4.4e-6'))**2
    mag=F('1.395e-5')
    assert a*c0 > (M*mag)**2*F('1.931')
    assert mag**2 > 8*c1*F('.0172')
    assert mag*F('1e-7')-F('3.17e-18') > F('.0002469')*4*c1
    assert mag*F('1e-8')-F('3.17e-18') > F('.00002468')*4*c1
    assert F('.3')+F('.316') < 4*F('.3')*(1-F('.316'))


def mass_moments(hd):
    # r-fold integrals of a piecewise constant majorant of |m''|, r=1,2,3.
    assert max(hd)<F('23.255')*S
    a1=a2=a3=F(0)
    caps={450:('8.01e-12','1.69e-6','.222'),
          500:('8.27e-12','2.10e-6','.316'),
          550:('8.45e-12','2.52e-6','.431')}
    for i,g in enumerate(hd,1):
        A=F('.28612')*(F(g,S)+2*F('.03')**2)/lo**2
        a3+=a2*h0+a1*h0**2/2+A*h0**3/6
        a2+=a1*h0+A*h0**2/2
        a1+=A*h0
        if i in caps:
            assert all(v<F(c) for v,c in zip((a1,a2,a3),caps[i]))


def grow(lower,short):
    # U and X in units of 10^-40. Third degree lower polynomial for exp(hA).
    unit=10**40
    start=F('2.4e-18') if short else U0
    u,x=int(start*unit),int(X0*unit)
    rate=4*c0*F('.684') if short else a*c0
    p,q=rate.numerator*h0,rate.denominator
    # Each pass rounds the two propagated coordinates down independently.
    times={}
    for i,value in enumerate(lower,1):
        r=value*h0
        u,x=(u+(p*r*u*3*q+p*(6*q*S+p*r)*x)//(6*q*q*S),
             x+(p*r*x*3*S+r*(6*q*S+p*r)*u)//(6*q*S*S))
        for k in (9,8,7):
            if x>unit//10**k:
                times.setdefault(k,t0+i*h0)
    return [times[k] for k in (9,8,7)]


if __name__=='__main__':
    margins()
    assert set(data['inputs'])=={f'{i}-{n}' for i in (0,1) for n in (8192,16384)}
    for name,case in data['inputs'].items():
        l,u,d=bins(case)
        mass_moments(d)
        gen=grow(l,False)
        pure=grow(l,True)
        assert all(t<=d for t,d in zip(gen,(412000,479000,547000)))
        if name.endswith('-16384'):
            assert gen[-1]<=533000
        assert all(t<=d for t,d in zip(pure,(253000,285000,316000)))
        print(name,'any seed',gen,'short seed',pure)
