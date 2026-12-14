"""Conditional scales and minimum growth for the same closed shell."""
from math import sqrt, log, asinh, pi, isclose, sinh
from fractions import Fraction
import mpmath as mp

MPC=3.0856775814913673e22
C=299792458.
H0=70000./MPC
HC=1.973269804e-16
MPL=2.435e18
T0=2.72548*8.617333262e-14
G0=43/11
CURV=(.01,.001,.0001)
# Representative rounded minimum. Enforce the constraint afresh.
AB=4.564736
MB=9.429262
MU=MB/AB**2
LAMBDA=(1-MU)/AB**2
EB=LAMBDA/(1+sqrt(1+LAMBDA))
assert 0<MU<.5 and isclose(EB*(2+EB),LAMBDA,rel_tol=1e-14)

def degrees():
    rows=[]
    for K in CURV:
        for n in (3,100,820,1104,1227,1716,3072,24576):
            k=sqrt(n*n-1)*MPC/radius(K)
            f=C*k/(2*pi*MPC)
            rows.append(dict(abs_OmegaK=K,n=n,radius_Gpc=radius(K)/MPC/1000,
                             k_per_Mpc=k,gradient_Hz=f,omega_over_H0=2*pi*f/H0))
    return rows

def radius(K):
    return C/(H0*sqrt(K))

def thresholds():
    rows=[]
    with mp.workdps(65):
        for K in CURV:
            h=mp.mpf('70000')/mp.mpf('3.0856775814913673e22')
            fac=h*mp.sqrt(str(K))/(2*mp.pi)
            for freq in ('1e-9','3.74e-9','1e-3'):
                f=mp.mpf(freq)
                n=int(mp.ceil(mp.sqrt(1+(f/fac)**2)))
                assert fac*mp.sqrt((n-1)**2-1)<f<=fac*mp.sqrt(n*n-1)
                assert n>=mp.mpf("2.7e19")*f
                rows.append(dict(abs_OmegaK=K,target_Hz=freq,first_n=n))
    return rows

def energy_bounds(tails):
    rows=[]
    for t in tails:
        N=t['n_min']
        if N<27_000_000_000:
            continue
        E=Fraction(t['gradient_upper'])+Fraction(t['velocity_upper'])
        for loss in (0,3):
            bound=E*Fraction(100,100-loss)**4/600
            e=0
            while bound<1:
                bound*=10
                e+=1
            ceiling=(bound*10000).__ceil__()
            rows.append(dict(p=t['p'],target_Hz='1e-9' if N==27_000_000_000 else '1e-3',
                             contraction_percent=loss,omega_proxy_upper=str(ceiling)+'e-'+str(e+4)))
    return rows

def hot(K,T,g):
    rh=radius(K)*(T0/T)*(G0/g)**(1/3)
    rho=pi*pi*g*T**4/30
    Y=rho*(rh/HC)**2/(3*MPL**2)
    return rh,rho,Y

def growth():
    rows=[]
    for K in CURV:
        for T,g in [(.005,10.75),(.01,10.75),(1e3,106.75)]:
            rh,rho,Y=hot(K,T,g)
            y=(Y+sqrt(Y*Y-4*MU*(1-MU)))/(2*(1-MU))
            density=Y/(2*EB*AB**2)
            limit=sqrt(6*EB*MPL**2/rho)*HC
            assert isclose(rh/(AB*limit),sqrt(density),rel_tol=1e-14)
            assert Y<y<density
            rows.append(dict(abs_OmegaK=K,T_GeV=T,g=g,radius_m=rh,required_aH=sqrt(Y-1),
                             min_N=log(Y)/2,with_mass_N=log(y)/2,
                             with_density_N=log(density)/2,L_ceiling_m=limit))
    return rows

def plateau():
    rows=[]
    for K in CURV:
        for L in (1.e-6,1.e-9):
            g=106.75
            rho=6*MPL**2*EB/(L/HC)**2
            T=(30*rho/(pi*pi*g))**.25
            rh,check,Y=hot(K,T,g)
            assert isclose(rho,check,rel_tol=1e-14)
            y=(rh/(AB*L))**2
            assert isclose(y,Y/(2*EB*AB**2),rel_tol=1e-14)
            tau=asinh(sqrt((y-1)*(1-MU)/(1-2*MU)))/sqrt(LAMBDA)
            for u in (0.,.001,1.,tau*.1,tau):
                z=sinh(sqrt(LAMBDA)*u)
                q=1+(1-2*MU)/(1-MU)*z*z
                speed2=AB**2*((1-2*MU)/(1-MU))**2*LAMBDA*z*z*(1+z*z)/q
                expected=(1-MU)*q+MU/q-1
                assert isclose(speed2,expected,abs_tol=5e-15,rel_tol=2e-14)
            assert isclose(q,y,rel_tol=5e-14)
            assert speed2>Y-1 and T>1e3
            rows.append(dict(abs_OmegaK=K,L_m=L,temperature_GeV=T,N=log(y)/2,
                             duration_model=tau,duration_s=tau*L/C,aH_end=sqrt(speed2),
                             ratio_dark_linear=MU/(y*Y)))
    return rows
