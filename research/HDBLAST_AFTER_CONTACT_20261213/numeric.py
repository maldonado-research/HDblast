"""Frequency and independent time checks of the prepared first variation."""
import json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn

a = .303**2/(6*np.pi**2)
mu, R = .28611890789888017, 10**6
M = 2*mu
U = np.hypot(M, 2*R)
c = 12/(4.69999989339909*452540941.5)
times = [0, 1e-8, 1e-7, 1e-6, 2e-6, 1e-5, 1e-4, .1, 1, 3, 10, 100, 300000, 906000]
radii = [R, 4*R, 100*R, 25000*R]


def need(condition, name):
    if not condition:
        raise ArithmeticError(name)


def static(K):
    x = K/np.hypot(K, mu)
    return a*(np.arcsinh(K/mu)-x+x**3/6)


def density(K, nu):
    u = np.sqrt((nu-M)*(nu+M))/nu
    rho = a*u*(3-u*u)/2

    def principal(L):
        edge = np.hypot(M, 2*L)
        x = 2*L/edge
        logs = (np.log(abs(edge-nu)/edge) + np.log1p(nu/edge)
                + 2*np.log(M/nu) - 2*np.log(x+u))
        return a*(np.arcsinh(L/mu)+x*(M/nu)**2/2)+rho*logs/2

    real = 1-a*np.log(K)+principal(K)-(c/nu)**2
    lower = principal(R)-(c/nu)**2
    # Above the preparation edge remove cancellation between the log terms.
    hi = nu > U
    x = 2*R/U
    t = (M/nu[hi])**2
    h = t/(1+u[hi])
    lower[hi] = (a*x*t/2+a*(2+u[hi])*h*h*np.arcsinh(R/mu)/2
                 + rho[hi]*(np.log((nu[hi]-U)/nu[hi])/2
                            + np.log1p(U/nu[hi])/2 + np.log1p(h/(x+u[hi])))
                 - (c/nu[hi])**2)
    p = rho * np.where(nu < U, real-lower, -lower)/(real**2+(np.pi*rho/2)**2)/nu
    need(np.all(p > 0), "positive density")
    return p


def panels(lo, hi, depth):
    """Resolve both edges geometrically and the broad interior in dyadic steps."""
    mid = (lo+hi)/2
    left = []
    x = mid
    while x-lo > lo*2.0**(-depth):
        left.append(x)
        x = (x+lo)/2
    right = []
    x = (mid+hi)/2
    while hi-x > hi*2.0**(-depth):
        right.append(x)
        x = (x+hi)/2
    grid = np.array(left[::-1]+right)
    return np.column_stack([grid[:-1],grid[1:]])


def spectrum(K, order, depth):
    V = np.hypot(2*K, M)
    grid = panels(M, U, depth)
    if K > R:
        grid = np.vstack((grid,panels(U,V,depth)))
    half = (grid[:,1]-grid[:,0])/2
    centers = grid[:,0]+half
    x, w = leggauss(order)
    nu = centers[:,None]+half[:,None]*x
    need(np.all((nu>M)&(nu!=U)&(nu<V)), 'cut edges')
    weights = density(K,nu)*half[:,None]*w
    # Twice the Legendre coefficients of p times each half-width.
    coeff = (weights @ legvander(x, order-1))*(2*np.arange(order)+1)
    coeff = coeff*(1j**np.arange(order))
    pk = 1-a*np.log(K)+static(K)
    ck = pk-static(R)
    height = ck/pk
    low = c/np.sqrt(pk)

    moment = np.sum(weights*nu**2)+height*low**2
    exact = (2*a*R**3/np.hypot(R,mu)+c**2)/(1-a*np.log(K))
    moment_error = float(abs(moment/exact-1))
    need(moment_error < (2e-10 if depth==40 else 2e-7), 'second spectral moment')

    def value(t):
        waves = spherical_jn(np.arange(order)[None,:], t*half[:,None])
        band = np.real(np.exp(1j*t*centers)*np.sum(coeff*waves, axis=1)).sum()
        return float(height*np.cos(low*t)+band)

    def laplace(s):
        # s times the transform
        z = s*s
        return height*z/(z+low**2)+np.sum(weights*z/(z+nu*nu))

    return float(ck), value, laplace, moment_error


def radial(K, n):
    """Gauss integration of W dr after r = mu sinh(t)."""
    x,w = leggauss(n)
    def segment(L,H):
        lo,hi = np.arcsinh([L/mu,H/mu])
        t = (lo+hi+(hi-lo)*x)/2
        u = np.tanh(t)
        return (np.cosh(t)*M, (hi-lo)/2*w*1.5*a*u*u*(1-u*u/3))
    o1,b1 = segment(0,R)
    o2,b2 = segment(R,K)
    return np.r_[o1,o2], np.r_[b1,b2], np.r_[np.zeros(n),np.ones(n)]


def oscillator(K, n, limit):
    """Direct quadrature of the oscillator equations, in time tau=Omega_K*eta."""
    omega,b,H = radial(K,n)
    bare = 1-a*np.log(K)
    ck = bare+b@H
    scale = np.hypot(2*K,M)
    rates = np.r_[omega,c]/scale
    weights = np.r_[b,1.]
    initial = np.r_[H,0.]
    size = len(rates)

    def rhs(t,state):
        v,der = state[:size],state[size:]
        d = (ck-weights@v)/bare
        second = rates**2*(d-v)
        second[-1] = rates[-1]**2*d
        return np.r_[der,second]

    tau = [0.,1.,4.,8.,16.,32.]
    sol = solve_ivp(rhs,(0,32),np.r_[initial,initial*0],method='DOP853',t_eval=tau,
                    rtol=limit,atol=limit/10)
    need(sol.success, 'oscillator')
    values = (ck - weights@sol.y[:size])/bare
    return np.array(tau)/scale,values


def row(K):
    ck, value, laplace, moment_error = spectrum(K,24,40)
    _, coarse, _, _ = spectrum(K,14,32)
    obs = list(map(value,times))
    grid = np.max(abs(np.array(obs)-np.array(list(map(coarse,times)))))
    need(grid < 1e-10 and abs(obs[0]-1) < 2e-13, 'spectral refinement')
    ts, direct = oscillator(K,144,1e-12)
    _, trial = oscillator(K,96,1e-10)
    ode_error = np.max(abs(direct-np.array(list(map(value,ts)))))
    ode_refine = np.max(abs(direct-trial))
    need(ode_error < 2e-11 and ode_refine < 2e-10, 'independent ODE')
    omega,b,H = radial(K,256)
    transform_error = []
    for s in [c,1e-6,1,10,1e3,U,1e8,1e11,.8+.6j,4e6+8e6j]:
        z = s**2
        kernel = b*omega**2/(z+omega**2)
        answer = (1-a*np.log(K)+kernel@H)/(1-a*np.log(K)+sum(kernel)+c*c/z)
        transform_error.append(abs(laplace(s)-answer))
    transform_error = max(transform_error)
    need(transform_error < 2e-12, 'transform')
    print('K, spectral refinement, ODE error, ODE refinement, transform error, moment error',
          K, grid, ode_error, ode_refine, transform_error, moment_error)
    return dict(K=K,C=ck,normalized=obs,shortTimes=ts.tolist(),direct=direct.tolist())


def survey():
    return dict(eta=times,rows=[row(k) for k in radii])


if __name__=='__main__':
    tests = survey()
    data = json.loads(Path(__file__).with_name('numeric.json').read_text())
    need(data['eta']==tests['eta'], 'times')
    for cur, ref in zip(tests['rows'], data['rows'], strict=True):
        need(cur['K']==ref['K'], 'radius')
        for key in ('C','normalized','shortTimes','direct'):
            need(np.allclose(cur[key],ref[key],atol=0,rtol=2e-11),key)
    print('Verified 56 time values, 24 oscillator values and 40 transforms.')
