"""Cold-bath identities, Gibbs stationarity and the two-mode crossover."""
import csv
from math import exp, sin, sqrt, tanh
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.special import expit

ROOT = Path(__file__).resolve().parent
RATIOS = (0, .01, .1, .25, .5, 1, 2, 4, 10, 100, 1000)
GAP = 1e-6
WIDTH = 1e-3


def coefficients(h, gamma, temperature):
    # h contains positive energies in any order. Keep D ratios in log space.
    if not temperature:
        return 0*gamma, gamma, gamma*(np.sign(h[None, :]-h[:, None])+1)/2
    x = -h/(2*temperature)
    z = -np.logaddexp(0., 2*x)
    gains = np.exp(x+.5*z)
    loss = np.exp(.5*z)
    log_d = x+z
    a = gamma*np.outer(gains,gains)
    r = a+gamma*np.outer(loss,loss)
    return a, r, r*expit(log_d[:, None]-log_d[None, :])


def identities():
    rng = np.random.default_rng(713)
    for n in (2, 5, 17, 54):
        for rank in (1, n):
            for _ in range(4):
                eps = rng.uniform(.5, 1.5, n)
                h = np.diag(eps)
                columns = rng.normal(size=(n, rank))+1j*rng.normal(size=(n,rank))
                gamma = columns @ columns.conj().T
                gamma /= np.trace(gamma)
                a, r, ell = coefficients(eps,gamma,0)
                assert np.max(abs(ell+ell.conj().T-r)) < 2e-14
                p = h@ell+ell.conj().T@h
                bound = np.diff(np.r_[0.,np.sort(eps)]).min()*np.diag(gamma)/4
                assert np.linalg.eigvalsh(p-np.diag(bound))[0] > -1e-14
                np.testing.assert_allclose(p, gamma*np.minimum.outer(eps,eps), atol=3e-14)
                for t in (.01, .05, .5, 1., 10.):
                    f = np.diag(expit(-eps/t))
                    a, r, ell = coefficients(eps,gamma,t)
                    assert np.linalg.eigvalsh(a)[0] > -3e-14
                    assert np.linalg.eigvalsh(r-a)[0] > -3e-14
                    np.testing.assert_allclose(ell+ell.conj().T,r,atol=2e-14)
                    np.testing.assert_allclose(ell@f+f@ell.conj().T,a,atol=1e-25,rtol=1e-12)
                cold = coefficients(eps,gamma,1e-9)[2]
                np.testing.assert_allclose(cold,coefficients(eps,gamma,0)[2],atol=1e-10)
    print('32 complex cold examples, 160 thermal cases passed')


def limits():
    gamma = np.ones((2,2))
    h = np.diag([1., 2.])
    p = (h@gamma+gamma@h)/2
    expected = (3-sqrt(10))/2
    assert abs(np.linalg.eigvalsh(p)[0]-expected) < 1e-14
    print('Smallest bare loss power for energies 1 and 2', expected)
    for gap in (0., 1e-8, GAP, 1e-4, .01):
        eps = np.array([1-gap/2, 1+gap/2])
        k = coefficients(eps,gamma,0)[2]+1j*np.diag([-gap/2,gap/2])/WIDTH
        for t in (.01, 1., 5., 10.):
            z = t*gap/(2*WIDTH)
            expected = exp(-t)*(1+.5*(t*sin(z)/z)**2) if gap else (1+exp(-2*t))/2
            assert abs(np.linalg.norm(expm(-t*k))**2/2-expected) < 1e-13
    print('Two distinct limiting fractions at five lifetimes',13.5*exp(-5),(1+exp(-10))/2)


def run(ratio, tol):
    # Reduced equation with negligible Fermi occupations omitted by definition.
    # Track V independently of the density matrix, with no bath seed.
    d, omega = GAP, GAP/WIDTH
    h1, h2 = 1-d/2, 1+d/2
    assert tanh(1/(4*max(ratio,1))) > (d/2)/(1+sqrt(h1*h2))

    def rhs(_, y):
        a,b,u,v,radiation = y
        theta = ratio*(max(0.,radiation)/2)**.25
        asymmetry = tanh(.25/theta) if theta else 1.
        p12 = 1-d*asymmetry/2
        return [-a-(1+asymmetry)*u, -b-(1-asymmetry)*u,
                -u-omega*v-.5*((1+asymmetry)*b+(1-asymmetry)*a),
                -v+omega*u, h1*a+h2*b+2*p12*u]

    result = solve_ivp(rhs,(0.,5.),[1.,1.,0.,0.,0.],method='DOP853',
                       rtol=tol,atol=tol*.01,max_step=.025)
    assert result.success
    a,b,u,v,w = result.y
    assert np.max(abs(h1*a+h2*b+w-2)) < 2e-13
    assert np.min(np.diff(w)) > -2e-13
    # det F = exp( -2 x ) for the chosen two-state loss.
    assert np.max(abs(a*b-u*u-v*v-np.exp(-2*result.t))) < 5e-12
    span = np.sqrt((a-b)**2+4*(u*u+v*v))
    assert min(a+b-span) > -1e-12 and max(a+b+span) < 2+1e-12
    return np.array([(a[-1]+b[-1])/2,w[-1]/2])


def main():
    identities()
    limits()
    result = np.array([run(k,2e-12) for k in RATIOS])
    check = np.array([run(k,1e-10) for k in RATIOS])
    diff = np.max(abs(result-check))
    print('Tolerance refinement',diff)
    assert diff < 1e-8
    z = 5*GAP/(2*WIDTH)
    assert abs(result[0,0]-exp(-5)*(1+12.5*(sin(z)/z)**2)) < 1e-11
    path = ROOT/'crossover.csv'
    if sys.argv[1:] == ['--write']:
        with path.open('w',newline='') as out:
            w = csv.writer(out,lineterminator='\n')
            w.writerow(['temperature_scale_over_gap','surviving_fraction','bath_energy_fraction'])
            for r,(a,b) in zip(RATIOS,result,strict=True):
                w.writerow([r,f'{a:.10f}',f'{b:.10f}'])
    recorded = np.loadtxt(path,skiprows=1,delimiter=',')
    np.testing.assert_array_equal(recorded[:,0],RATIOS)
    np.testing.assert_allclose(recorded[:,1:],result,rtol=0,atol=2e-9)
    print('Checked eleven heating trajectories')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
