"""Independent finite-time covariance and commutator via Fourier-Legendre modes."""
from math import pi, exp, log
import numpy as np
from scipy.special import roots_legendre, spherical_jn
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import legvander

H, tau, X, T, h = .282, .00343, 2., 72., 1.5
k, G, end = 1/(H*tau), 10.05/H, .05
lam = k-h


def adjoint(n):
    def rhs(t, rows):
        A,B,C = rows.reshape(3,2)
        return np.r_[(X*exp(-t))**2*B, -A+3*B+G*C, k*(C-B)]
    sol = solve_ivp(rhs,(end,0.), [1.,0.,0.,1.,0.,0.],method='DOP853',
                    dense_output=True,rtol=3e-13,atol=1e-15)
    assert sol.success
    t,w=roots_legendre(n+16)
    u=(t+1)*end/2
    a,_,c=sol.sol(u).reshape(3,2,-1)
    f=(X*np.exp(-u))**h*(-a+G*c)
    coeff=(f*w) @ legvander(t,n-1)*(np.arange(n)+.5)
    assert np.max(abs(coeff[:,-3:]))<2e-9
    return sol.y[:,-1].reshape(3,2),coeff


def check(upper,n,order):
    (a,b,c),coeff=adjoint(n)
    v,w=roots_legendre(order)
    edges=np.r_[0.,.5,1.5,4.,12.,32.,72.,np.linspace(150.,upper,1+int(upper/180))]
    half=np.diff(edges)[:,None]/2
    nu=(edges[:-1,None]+half*(1+v)).ravel()
    arg=nu*end/2
    l=np.arange(n)
    f=coeff @ (spherical_jn(l[:,None],arg)*1j**l[:,None])
    xf=X*exp(-end)
    rf=np.array([0.,-xf**h])
    response=f*(end*np.exp(1j*arg))+rf[:,None]*np.exp(2j*arg)
    measure=(half*w).ravel()*2/pi*k*k*nu/((nu*nu+h*h)*(nu*nu+lam*lam))
    sym=measure*(10+.05/np.tanh(nu/(2*T)))/H
    # Nonoscillating diagonal endpoint contribution above the cutoff.
    tail=G*k*k/(pi*(lam*lam-h*h))*np.log1p((lam*lam-h*h)/(upper**2+h*h))
    p0=np.array([[1+X**2,-X**2],[-X**2,X**4]])
    out=[]
    for alpha in (0.,.5,1.):
        m=np.column_stack((a-alpha*G*c,b))
        ri=X**h*alpha*b
        r=response+ri[:,None]
        covariance=m@p0@m.T+((r.conj()*sym)@r.T).real
        covariance+=tail*(np.outer(ri,ri)+np.outer(rf,rf))
        comm=X**3*np.linalg.det(m)+G*measure @ (r[0].conj()*r[1]).imag
        ratio=np.linalg.det(covariance)/xf**6
        assert ratio>=1 and abs(comm/xf**3-1)<1e-5
        print('cut',upper,'alpha',alpha,'commutator ratio',comm/xf**3,'det ratio',ratio)
        out.append(ratio)
    return out


if __name__=='__main__':
    coarse=check(100000.,44,16)
    fine=check(240000.,56,20)
    np.testing.assert_allclose(coarse,fine,rtol=1e-5)
