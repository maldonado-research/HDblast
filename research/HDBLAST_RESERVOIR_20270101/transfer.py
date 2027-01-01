"""Late covariance for a massless mode and two velocity-coupled baths."""
from functools import lru_cache
from math import exp, pi, sqrt
import numpy as np
from scipy.special import roots_legendre

HUBBLE_WEIGHT = 1.5


def project(H, tau, X):
    """Adjoint of the drift. Terms already include X**(2j)."""
    G, d = 10.05/H, H*tau
    a, b = [1.], [1/(3+G)]
    c = b.copy()
    for n in range(2, 64, 2):
        a.append(-X*X*b[-1]/n)
        b.append(a[-1]/(3+n+G/(1+n*d)))
        c.append(b[-1]/(1+n*d))
    if max(abs(a[-1]), abs(b[-1])) > 1e-25:
        raise ArithmeticError("Series did not converge")
    return sum(a),np.array(b),sum(c)


@lru_cache(maxsize=None)
def rule(order):
    return roots_legendre(order)


def spectral(H, tau, X, temperature, order=36):
    """Return oscillator frequencies and their contributions to Var(B)."""
    h = HUBBLE_WEIGHT
    if min(H,tau,X,temperature)<=0 or H*tau >= 1/h:
        raise ValueError("Require positive inputs and kappa > h.")
    k = 1/(H*tau)
    lam = k-h
    nodes, weights = rule(order)
    # Composite quadrature including a reciprocal tail extending to infinity.
    cuts = np.unique([0.,h,10.,temperature,lam,4*max(lam,temperature)])
    half = np.diff(cuts)[:,None]/2
    nu = (cuts[:-1,None]+half*(nodes+1)).ravel()
    dw = (half*weights).ravel()
    nu = np.r_[nu,2*cuts[-1]/(nodes+1)]
    dw = np.r_[dw,2*cuts[-1]*weights/(nodes+1)**2]
    density = (2/pi)*dw*k*k*nu/((nu*nu+h*h)*(nu*nu+lam*lam))
    return nu, density*10/H, density*.05/H/np.tanh(nu/(2*temperature))


def coefficients(H, tau, X, temperature, order=36):
    """Variance polynomial in the initial shear, split by source."""
    h, G = HUBBLE_WEIGHT, 10.05/H
    A, terms, C = project(H,tau,X)
    B = sum(terms)
    nu,cold,hot = spectral(H,tau,X,temperature,order)
    n = 2*np.arange(len(terms))[:,None]
    integral = ((2*h+n)*terms[:,None]/(h+n-1j*nu)).sum(axis=0)
    def moments(weights):
        return X**3*np.array([weights @ abs(integral)**2,
                              -2*B*(weights @ integral.real),B**2*weights.sum()])
    seed = np.array([(A-X*X*B)**2+X*X*A*A,
                     -2*G*C*((1+X*X)*A-X*X*B),(G*C)**2*(1+X*X)])
    noise0,noise1 = moments(cold),moments(hot)
    vB = cold.sum()+hot.sum()
    shift = (1+X*X)/X**3 * G/(H*tau)
    return seed,noise0,noise1,vB,shift


def results(H,tau,X,temperature,prep,order=36):
    seed,cold,hot,vB,shift = coefficients(H,tau,X,temperature,order)
    a = vB/(vB+shift) if prep=='least_work' else float(prep)
    # Direct evaluation protects the seed near a cancellation.
    A,terms,C = project(H,tau,X)
    A -= a*(10.05/H)*C
    field = (A-X*X*sum(terms))**2+(X*A)**2
    v = np.array([1.,a,a*a])
    S0,S1 = cold@v,hot@v
    assert S0>0 and S1>0 and abs(seed@v-field)<1e-11
    work = .5*((1-a)**2*vB + a*a*shift)
    return dict(alpha=a,seed=field,vacuum=S0,warm=S1,
                variance=field+S0+S1,work=work,
                initial_det=1+(1+X*X)*(1-a)**2*vB/X**3)
