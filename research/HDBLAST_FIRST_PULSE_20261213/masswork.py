"""Rational checks for the work, density and early return comparisons."""
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt, factorial
from pathlib import Path
import runpy
from zipfile import ZipFile

if not __debug__:
    raise SystemExit('Keep assertions enabled.')

pi0, pi1 = F('3.141'), F('3.142')
q, mu = F('.303'), F('.28612')
T, kappa, Kmax = 906000, F('.005'), 25*10**9
c = F('5.65e-9')
aM, bM = F('1.4e-11'), F('1.9e-6')
Q0, X0 = F('2e-28'), F('3.17e-18')
lo, hi = 452540941, 452540942
alpha = F('.9999')


def mass():
    assert q*q/(2*pi0**2) < kappa
    assert F('.28611')*alpha > F('.28')
    assert 2*Kmax/F('.28')+1 < F('2.718')**26
    j, l = F('.361'), F('.146')
    assert 26*kappa < j*j and kappa/(3*F('.28')**2) < l*l
    H, span = F('.03'), F('.002')
    dm = mu*H*span
    dm1 = F('1.9e-11')
    assert mu*H/lo < dm1 and mu*F('.000046')/lo < F('2.92e-14')
    E = F('.0132')
    L = 1/F('4.69')**2 + 2*H**2 + F('1e-15') + (1+E)*(6*E+F('2e-10'))
    assert L < F('.14')
    dm2 = mu/lo*(F('.0264')+span*(F('.14')+2*H**2))
    assert j*(dm1+F('2.92e-14')+dm2)+l*dm1*dm < aM
    assert (l*dm)**2 < 2*F('.96')*bM*bM
    assert bM+H*span < F('6.2e-5')
    assert 3/(F('4.71')*hi) > F('1.4e-9')
    assert X0**2/(2*F('1.4e-9')) < F('4e-27')
    # If U=max(P,1e-12) then Qmax < 2U by evaluating the quadratic at 2U.
    U = F('1e-12')
    assert Q0/U + F('1.98')+aM*F('1.415')/F('1e-6')+2*bM < 2
    assert F('1.415')**2 > 2
    assert Q0/U + aM*F('1.415')/F('1e-6')+2*bM < F('.000024')
    assert F('1.87')*F('4e-27')/U + F('.102') + F('.000024') < F('.1021')
    v = F('.000109')
    assert 2*c/F('.96') < v*v
    assert F('4e-27')/U < (1-9000*v)**2 and 8200*v < F('.9')
    assert (2-(1-v*8000)**3-(1-v*8200)**3)/(3*v) > 6000
    for gamma, ratio in (('3e-7','.0009'),('7e-8','.0002'),('1e-8','.000018')):
        assert 6000*F(gamma) > F('1.87')*F(ratio)+F('.000024')+F('3e-8')
    # A lower crossover tied to the achieved electric amplitude.
    U=F('2.4e-16')
    assert F('1.54e-8')**2 < U
    assert Q0/U+F('1.98')+aM*F('1.415')/F('1.54e-8')+2*bM < 2
    assert F('.48')*F('3.25e-8')**2 > 2*U
    offset = Q0+j*F('2.92e-14')*F('1e-14')+j*j*dm1*dm1/4
    slope = j*F('8.01e-12')+l*dm1*dm
    assert offset/U+slope*F('1.415')/F('1.54e-8')+2*bM < F('.00027')
    assert F('4e-27')/U < (1-9000*v)**2
    assert 9000*v < F('.99')
    assert 6000*F('3e-7') > F('1.87')*F('.0008')+F('.00027')+F('3e-8')
    assert 6000*F('7e-8') > F('1.87')*F('.00008')+F('.00027')+F('3e-8')
    center=(1-(1-4000*v)**3)/(3*v)
    outer=((1-4000*v)**3-(1-8000*v)**3)/(3*v)
    assert (101*center+106*outer)*F('1e-9') > F('.00031')
    assert F('.00031') > F('1.87')*F('.00002')+F('.00027')+F('3e-8')
    print('Checked integrated mass work and conditional return bounds.')


step = F('1e-16')


def root(z):
    return isqrt(z//(step*step))*step


def decay(z):
    # Bernoulli product rounded down at each squaring.
    assert 0 <= z < 2**24
    scale = 10**32
    x = (1-z/2**24)*scale//1
    for _ in range(24):
        x = x*x//scale
    return F(x,scale)


def strip(x,y,R,J,separated,short):
    if short:
        gamma2 = 11*x**10*R**2
        B2 = 2*J**2*((1-x) if separated else 1)
    else:
        gamma2 = 2*J**2*((1-y) if separated else x)
        B2 = 11*y**10*R**2
    gamma = root(F(gamma2))
    if gamma < 10000:
        return 0
    B = root(F(B2))+step
    width = F('.994')*gamma
    s = root(width/(pi1*T))
    theta = min(pi0/4,s/B)
    assert 0 < theta and 2*theta < pi0/2+step
    U = 3*(s+step)
    assert U < 10 and pi0*T*U**2/width > 8
    # Average over five equal angular intervals by convexity of exp(-z).
    angular = sum(decay((2*theta*B/(5*s))**2*F(3*i*i+3*i+1,3))
                  for i in range(5))/5
    gain = (q*q*gamma*width**2/(2*pi1**3*F('2.72')*T)
            *decay(mu*mu/(s*s))*F('.999')*angular)
    error = q*q*U**2*(mu*mu+(U+2*s)**2)/(4*pi0**2*F('.003'))
    return (y-x)*4*theta/pi1 * max(0,root(gain)-root(error)-step)**2


def budget(separated,R,J,K0,ceiling,limit,minimum):
    assert F('3.317')**2>11 and F('1.415')**2>2
    assert (F('3.317')*R+F('1.415')*J)**2 + 10**2 < K0**2
    assert F('1e-28')*(1+Kmax/F('.28')) < F('4e-9')**2
    assert sum(F(8**i,factorial(i)) for i in range(14)) > 1000
    assert sum(F(1,factorial(i)) for i in range(6))+F(7,6*720) < F('2.72')
    W = F('4e-27')+X0*(R+J)+c*(R**2+F(J**2,4))/2
    room = ceiling*(1-bM)-Q0-F('1.98')*W
    assert room>0 and aM*aM*ceiling < room*room
    assert F('2.001e-25')*ceiling/alpha**4 < limit
    for short in (False,True):
        grid=[]
        for i in range(97):
            z=F(i,96)
            if not short:
                t=F('.08')*z
            elif separated:
                t=1-(1-z)**2/2
            else:
                t=(1+z)/2
            grid.append(t)
        cost=sum(strip(x,y,R,J,separated,short) for x,y in zip(grid,grid[1:]))
        print('Separated only, harmonic, vacuum cost lower (rounded), cap',
              separated,12 if short else 3,round(float(cost),4),ceiling)
        assert cost>minimum
        assert (root(F(minimum))-F('4e-9'))**2>ceiling


def knots(extended=False):
    folder = Path(__file__).resolve().parent.parent/'HDBLAST_PAIR_SOURCE_20261213'/'previous'
    helper = folder/'excursion.py'
    assert sha256(helper.read_bytes()).hexdigest() == 'b96698bf6e2b1bd4d838941c3817cfb2f9745a1fe3a6394fd5b833714e799314'
    lib = runpy.run_path(str(helper))
    D, bracket, advance, intersect, acceleration = [lib[n] for n in
        ('D', 'bracket', 'advance', 'intersect', 'acceleration')]
    with ZipFile(folder/'inputs.zip') as ar:
        raw = ar.read('base/input.json')
    assert sha256(raw).hexdigest() == 'ac3d635732935ec909bd0cb8537409ea027fc833cb285ece6f0bca99fc6e65ac'
    data = json.loads(raw)
    assert lo<F(data['rate'])<hi and len(data['inputs'])==4
    ends=(410000,437000,440000,441000,445000,449000,450000)
    cutoff=577000 if extended else ends[-1]
    for name,case in data['inputs'].items():
        assert 5201350000<case['B']<5201360000
        assert case['incident'][0]==[0,0] and case['first_state'][2:4]==[0,0]
        t=j=phi=u=(0,0)
        low=[D*10**5]*len(ends)
        negative=0
        Harea=0
        for tn,jn in case['incident'][1:]:
            tt,jj=bracket(tn),bracket(jn)
            h=tt[0]-t[1],tt[1]-t[0]
            assert h[0]>0
            if t[0]*lo>cutoff*D:
                break
            current=min(j[0],jj[0]),max(j[1],jj[1])
            span=0,h[1]
            speeds=-168*D//1000,168*D//1000
            phis=intersect((-D//2500,D//2500),advance(phi,span,speeds))
            for _ in range(4):
                slopes=acceleration(speeds,phis,current)
                speeds=intersect(speeds,advance(u,span,slopes))
                phis=intersect(phis,advance(phi,span,speeds))
            l,r=phis
            b=(lib['coupling'](max(abs(l),abs(r)))[0],lib['coupling'](max(0,l,-r))[1])
            bu=lib['product'](b,speeds)
            pressure=max(abs(current[0]-bu[1]),abs(current[1]-bu[0]))
            Harea+=h[1]*(142*D**2//1000+max(map(abs,current))**2+pressure**2)
            drive=slopes[0]-6*D//1000
            negative+=max(0,-drive)*h[1]
            if tt[1]*hi*10000>=1000*9999*D:
                for i,end in enumerate(ends):
                    if t[0]*lo<=end*D:
                        low[i]=min(low[i],drive)
            phi=intersect(phis,advance(phi,h,speeds))
            u=intersect(speeds,advance(u,h,slopes))
            t,j=tt,jj
        else:
            raise ArithmeticError('incident coverage')
        variation=negative*F(5201360000,lo*D**2)
        if extended:
            assert variation < F('.01265')
            if name.endswith('-16384'):
                assert variation < F('.0016')
            print(name,'downward variation through 577000 (upper, rounded)',float(variation))
            continue
        assert variation < F('3e-8')
        rate=[F(r*5201350000,hi**2*D)*alpha**2 for r in low]
        print(name,'lower conformal slopes (rounded)',*(float(x) for x in rate))
        assert all(x>F(y) for x,y in zip(rate,('3e-7','9e-8','7e-8','6.3e-8','3.8e-8','1.6e-8','1e-8')))
        m2=mu*Harea/(lo*D**3)
        print('max m2',float(m2))
        assert m2<F('8.01e-12')


if __name__ == '__main__':
    mass()
    budget(False,9000000,2000000,10**8,460000,F('9.22e-20'),480000)
    budget(True,275000,53000,4000000,430,F('8.62e-23'),474)
    knots()
