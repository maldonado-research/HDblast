"""Numerical check near the end of turn-on, using NumPy and SciPy."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import roots_laguerre, roots_legendre

radius = 1.8
A = np.sqrt(1+radius**2)
g = 3*A/radius-radius/A
initial = (A-np.sqrt(A**2-8/radius**2))/(2*radius)


def source(s):
    """This calculation uses only the initial rising segment."""
    assert np.all((s>=0) & (s<=.1))
    w = np.sin(5*np.pi*s)**2
    age = s/2-np.sin(10*np.pi*s)/(20*np.pi)
    sigma = g/(8+(g/initial-8)*np.exp(g*age))
    full = sigma*(g-8*sigma)
    current = w*full
    slope = full*(5*np.pi*np.sin(10*np.pi*s)+w*w*(16*sigma-g))
    width = 1.01*full/(800*(sigma/.10278215)**2.5)
    return sigma,current,slope,width,w


def probe(n):
    # The transformation makes both cube-root endpoints smooth.
    x,weights = roots_legendre(n)
    angle = np.pi*(x+1)/4
    sn,cs = np.sin(angle),np.cos(angle)
    norm = sn**6+cs**6
    u = sn**6/norm
    taper = u+(1+(sn**2-cs**2)/np.cbrt(norm))/8
    angular = weights*(1.5*np.pi)*(sn*cs)**5/norm**2
    assert abs(sum(angular)-1)<1e-10
    lag,delay_weight = roots_laguerre(n)

    def slack(tau,s):
        # Direct convolution of the injected power in each branch.
        times = np.array([tau,2*tau])[:,None]
        _,past,rate,f,_ = source(s-times*lag)
        feed = (past+times*rate)/2
        sigma,J,_,_,w = source(s)
        assert np.max(abs(feed@delay_weight-J/2))<1e-13
        q = 1e-8+f[:,:,None]*taper
        power_deficit = (1-np.sqrt(1-np.cbrt(q)**2))@angular
        missing = np.sum((feed*power_deficit)@delay_weight)
        K = radius/(6*(A-2*radius*sigma))
        return K*((1-w)*sigma*(g-8*sigma)+missing)-tau*J/2-5e-6

    def minimum(tau):
        # Search the last ten millionths of an emitter time unit.
        # Scaling the distance to .10 avoids a large absolute stopping error.
        result = minimize_scalar(lambda y:slack(tau,.1-y*1e-6),
                                 bounds=(0,10),method='bounded',
                                 options={'xatol':1e-7})
        assert result.success and 0<result.x<10
        assert result.fun<min(slack(tau,.1),slack(tau,.09999))
        return result.fun,.1-result.x*1e-6

    boundary = brentq(lambda tau:minimum(tau)[0],.000162,.0001624,xtol=1e-16)
    residual,age = minimum(boundary)
    check,_ = minimum(.00016)
    print('Nodes, candidate residence time, emitter age, margin at 0.00016',
          n,boundary,age,check)
    assert abs(residual)<1e-14 and .00016220<boundary<.00016222
    assert .0999983<age<.0999985 and 2.16e-7<check<2.17e-7
    return np.array([boundary,age,check])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Use assertions.')
    delta = np.abs(probe(48)-probe(80))
    print('Absolute changes under refinement',*delta)
    assert np.all(delta<[1e-12,1e-9,1e-13])
