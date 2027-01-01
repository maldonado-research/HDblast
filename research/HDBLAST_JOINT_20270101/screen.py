"""Thermal flux and pressure of one inertial layer and series spring."""
import sys
from math import pi, sqrt
import numpy as np
from scipy.special import roots_legendre, zeta
from scipy.interpolate import CubicSpline

ELL = 4244281.461733577
G = 106.75
BETA = 15*zeta(5)/(pi**5*G)
TEMP = (180/(pi*pi*G))**.25*sqrt(ELL)


def weights(n, m, alternative=False):
    u, w = roots_legendre(n)
    v, z = roots_legendre(m)
    if alternative:
        a = 1-((1-v)/2)**2
        wa = 3*a*np.sqrt(1-a*a)*(1-v)*z/2
        x = 56*((u+1)/2)**3
        wx = 84*((u+1)/2)**2*w
    else:
        a = np.cos((v+1)*pi/4)
        wa = 3*a*(1-a*a)*z*pi/4
        x = 50*((u+1)/2)**2
        wx = 25*(u+1)*w
    return x, wx*x**4/(24*zeta(5)*np.expm1(x)), a, wa


def moments(scales, n, m, alternative=False):
    x, wx, a, wa = weights(n, m, alternative)
    assert abs(wx.sum()-1)<2.e-12 and abs(wa.sum()-1)<2.e-12
    out=[]
    for dT in scales:
        j=(x[:,None]*dT)**2
        den = (1+a-j)**2+(1+a)**2*j
        rate = (wx@(4*a/den))*wa
        out.append((rate.sum(),rate@a))
    return np.array(out)


def rates(fine):
    n,m,k=(216,48,1201) if fine else (144,32,601)
    scale=np.expm1(np.linspace(0,np.log(65),k))
    values=moments(scale,n,m,fine)
    spline=CubicSpline(scale,values)

    def J_and_P(d, r):
        if r<=0:
            return 0.,0.
        temp=TEMP*r**.25
        assert d*temp<=scale[-1]
        j,p=spline(d*temp)
        assert 0<p<j<1
        scale_factor=4*BETA*temp*r
        return scale_factor*j,scale_factor*p
    return J_and_P


def noise():
    """Check thermal force variance ratios with the endpoint held fixed."""
    from scipy.integrate import quad
    tau,d=.00343,.035
    b=tau/d
    for temp,f,local,uniform in [(112,.00056042,.998339,.723263),
                                 (200,.00007558,.999549,.794243),
                                 (400,.00000634,.999895,.842923)]:
        def measure(u):
            return u/np.expm1(u)/(1+(tau*temp*u)**2) if u else 1.
        def reflected(u):
            x=d*temp*u
            return measure(u)*x**4/(4+x**4)
        direct=quad(reflected,0,60,epsabs=1e-12)[0]/quad(measure,0,60,epsabs=1e-12)[0]
        for alt in (False,True):
            u,w,a,wa=weights(320,72,alt)
            x2=(d*temp*u[:,None])**2
            transmission=(4*a/((1+a-x2)**2+(1+a)**2*x2))@wa
            B=1/(1+(tau*temp*u)**2)
            f_calc=w@transmission
            local_calc=1-((B*w)@transmission)/(B@w)
            weight=w*B/u**3
            uniform_calc=(weight@(1-4/(4+(d*temp*u)**4)))/weight.sum()
            assert abs(f_calc-f)<5e-9 and abs(local_calc-local)<5e-7
            assert abs(uniform_calc-direct)<1e-10 and abs(uniform_calc-uniform)<5e-7
        print('Temperature, leakage, local and uniform variance ratios',temp,f_calc,local_calc,direct)
    numerical=2*b/pi*quad(lambda x: x**4/(4+x**4)/(1+(b*x)**2),0,np.inf,
                         epsabs=1e-12,epsrel=1e-12)[0]
    assert abs(numerical-(1+b)/(1+2*b+2*b*b))<1e-12
    assert direct<numerical<.9035491


def check():
    noise()
    # Solve incoming and outgoing flux amplitudes using the two local balances.
    for a in [1.,.99,.5,.001,1.e-7]:
        for x in [0.,.01,1.,2.,100.,30000.]:
            matrix=np.array([[a-1j*x,1],[-1,1-1j*x]])
            p,f=np.linalg.solve(matrix,np.diag([2*sqrt(a),-2]))
            S=np.array([sqrt(a)*p-[1,0],f+[0,1]])
            np.testing.assert_allclose(S.conj().T@S,np.eye(2),atol=4e-14,rtol=0)
            t=4*a/((1+a-x*x)**2+(1+a)**2*x*x)
            np.testing.assert_allclose(abs(S[[0,1],[1,0]])**2,t,rtol=1e-13)
    probe=np.geomspace(.0001,63.9,401)
    expected=moments(probe,320,72)
    for fine in [False,True]:
        J=rates(fine)
        values=np.array([J(t/TEMP,1.) for t in probe])/(4*BETA*TEMP)
        print('maximum sampled relative error, refined',fine,np.max(abs(values/expected-1)))
        np.testing.assert_allclose(values,expected,rtol=3e-6 if not fine else 2e-7,atol=0)
    for d in [.02,.035,.05]:
        for temp in [112.,400.]:
            print('filter time, TL, heat moment, pressure moment',d,temp,*moments([d*temp],200,64)[0])


if __name__=='__main__':
    if not __debug__:
        sys.exit('Enable assertions')
    check()
