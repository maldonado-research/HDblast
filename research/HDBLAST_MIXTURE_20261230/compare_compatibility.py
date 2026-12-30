"""Pointwise Frobenius test for a round conserved stiff fluid. See compatibility.md."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline


def dot(x, y):
    return np.sum(x*y, axis=-1)


def sq(x):
    return dot(x, x)


def polynomial(R, k, sigma, phi, V, N, X, Y, lam):
    # All vector arrays have shape (time, number of real amplitudes).
    m = lam/R[:, None]**2
    W = sigma[:, None]*N-k[:, None]*V
    Z = X-3*W+m*phi
    v, n, ang = sq(V), sq(N), dot(m*phi, phi)
    s = (v-n-ang)/2
    assert np.all(s > 0)
    V0, N0 = V-k[:, None]*phi, N-sigma[:, None]*phi
    st = dot(V,X)-dot(N,Y)-dot(m*phi,V0)
    sh = dot(V,Y)-dot(N,Z)-dot(m*phi,N0)
    # Signed Hessian contraction, with mixed and angular terms.
    hess = (sq(X)-2*sq(Y)+sq(Z)+2*(dot(m*N0,N0)-dot(m*V0,V0))
            +dot(m*(lam-2)*phi/R[:, None]**2,phi)-2*dot(m*phi,W)+3*sq(W))
    ric = 8*s+6*(v*v+n*n-2*dot(V,N)**2+ang*ang/3)
    mix = hess+ric+3*(-k*st+sigma*sh)  # 4 s_uv
    b = 2*(sigma**2-k**2)-4/3-(v-n)+(mix/s-(st**2-sh**2)/s**2)/6
    plus = -(k+sigma)**2-sq(V+N)/2-(k+sigma)*(st+sh)/(4*s)
    minus = -(k-sigma)**2-sq(V-N)/2-(k-sigma)*(st-sh)/(4*s)
    return plus, b, minus, 2*s/sq(V+N), sq(V-N)/(2*s)


def control():
    # A single radial scalar with timelike gradient is itself a stiff fluid.
    k, sigma = np.array([.5,.3,.5,.4]), np.array([1.2,1.3,1.5,.8])
    V,N,X,Y = np.array([[3,2,1,.2],[.1,.03,.5,.1],[5,-3,2,10],[-2,-.3,-.3,-1]]).T[:,:,None]
    p,b,m,lo,hi = polynomial(np.full(4,4.),k,sigma,0*V,V,N,X,Y,np.array([0]))
    z = ((V-N)/(V+N)).ravel()
    assert np.max(abs(lo-z)+abs(hi-z)+abs((p*z+b)*z+m)) < 1.e-12


def check(path):
    with np.load(path) as f:
        d, phi, V, N = [f[q] for q in ('d','trace','v','n')]
    R,k,rho,tau,p = d[:,[0,1,2,5,30]].T
    sigma = 1.125+rho
    a = (sigma-3*(rho+p))[:, None]
    keep = (R>=4)&(R<=4.75)
    def run(derivative):
        X,Y = derivative(V)-a*N, derivative(N)-a*V
        fp,b,fm,lo,hi = polynomial(R,k,sigma,phi,V,N,X,Y,np.array([63,63,35,35]))
        assert np.all((fp[keep] < 0)&(0 < lo[keep])&(lo[keep] <= hi[keep]))
        def value(z):
            return ((fp*z+b)*z+fm)[keep]
        return np.minimum(value(lo),value(hi))
    full = run(lambda w:CubicSpline(tau,w)(tau,1))
    local = run(lambda w:np.gradient(w,tau,axis=0))
    print(path.stem,len(full),*(format(x,'.9g') for x in
          [min(full),min(local),max(abs(full-local))]))
    assert min(full)>148 and min(local)>148
    return len(full)


if __name__ == '__main__':
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit('python3 -IB compare_compatibility.py PROFILE_FOLDER')
    control()
    print('run nodes spline_min three_point_min max_change')
    total = sum(check(Path(sys.argv[1])/(grid+'_'+drive+'_fields.npz'))
                for grid in ('pilot','mesh') for drive in ('disabled','centered','offset'))
    assert total==5732
