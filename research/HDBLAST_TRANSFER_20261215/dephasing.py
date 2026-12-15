"""Exact Poisson identities and independent runs for a pulse with dephasing."""
from math import sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm

# Start, first alone, second alone, both converted, redirected.
H = np.array([[0,1,1,0,0], [1,0,0,1,0], [1,0,0,1,0],
              [0,1,1,0,1], [0,0,0,1,0]], dtype=int)
N = np.array([0,1,1,2,2])


def verify_poisson(n):
    # Integer real and imaginary parts of 200 Z.
    if n == 4:
        a = np.diag([25,0,0,-25])
        b = np.array([[0,-25,-25,0], [25,0,0,-25], [25,0,0,-25], [0,25,25,0]])
        mu = 100
    else:
        a = np.array([[34,0,0,15,0], [0,39,-20,0,5], [0,-20,39,0,5],
                      [15,0,0,-31,0], [0,5,5,0,-81]])
        b = np.array([[0,-30,-30,0,-5], [30,0,0,-40,0], [30,0,0,-40,0],
                      [0,40,40,0,-40], [5,0,0,40,0]])
        mu = 120
    h = H[:n,:n]
    assert np.array_equal(a.T,a) and np.array_equal(b.T,-b)
    lhs = b@h-h@b+np.diag(np.diag(a))-a
    assert np.array_equal(lhs,np.diag(100*N[:n]-mu))
    assert not np.any(h@a-a@h-b)
    r = max((abs(a)+abs(b)).sum(axis=1))
    assert r == (75 if n==4 else 166)
    return int(mu), int(a[0,0]), int(r), (a+1j*b)/200


def compare(n, collective, nu=1., exposure=100.):
    h = H[:n,:n].astype(float)
    obs = N[:n]/2.
    # Restrict to the reachable permutation-symmetric sector only for
    # checking the dissipative spectral gaps. Integrate in the full basis.
    p = np.eye(n)
    if collective:
        p[:,1] = (p[:,1]+p[:,2])/sqrt(2)
        p = np.delete(p,2,axis=1)
    def generator(v, energies):
        eye = np.eye(len(v))
        decay = np.not_equal.outer(energies,energies) if collective else 1-eye
        return (-1j*(np.kron(v,eye)-np.kron(eye,v.T))
                -nu*np.diag(decay.ravel().astype(float)))
    small = generator(p.T@h@p, np.diag(p.T@np.diag(obs)@p))
    assert sorted(np.linalg.eigvals(small).real)[-2] < -1.e-3
    rho = np.zeros((n,n),complex)
    rho[0,0] = 1.
    size = n*n
    augmented = np.zeros((size+1,size+1), complex)
    augmented[:size,:size] = generator(h,obs)
    augmented[-1,:size] = np.diag(obs).ravel()
    result = expm(augmented*exposure)[:,0]
    final = result[:-1].reshape(n,n)
    avg = result[-1].real/exposure
    mask = np.equal.outer(obs,obs) if collective else np.eye(n)
    def rhs(t, state):
        r = state[:-1].reshape(n,n)
        dr = -1j*(h@r-r@h)+nu*(mask*r-r)
        return np.append(dr.ravel(),obs@r.diagonal())
    independent = solve_ivp(rhs, (0,exposure), np.append(rho.ravel(),0.),
                            method='DOP853',rtol=1e-11,atol=1e-13)
    assert independent.success
    assert np.max(abs(independent.y[:,-1]-result)) < 2.e-9
    assert abs(final.trace()-1)<1e-10 and np.linalg.eigvalsh(final)[0]>-1e-11
    assert abs(np.trace(final@h)) < 1.e-11
    if not collective:
        mu, start, r, z = verify_poisson(n)
        predicted = mu/200+(np.trace(final@z).real-start/200)/exposure
        assert abs(predicted-avg) < 2e-12
    print(n, 'count' if collective else 'occupation', 'mean', avg,
          'final fraction', float(obs@final.diagonal().real))
    return avg


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    m4,z4,r4,_ = verify_poisson(4)
    m5,z5,r5,_ = verify_poisson(5)
    # Exact comparison in units 1/(200 X), X=100.
    lower = 100*(m5-m4)-r5-z5-r4+z4
    assert lower == 1750
    for collective in (False, True):
        off = compare(4,collective)
        on = compare(5,collective)
        if not collective:
            assert on-off >= lower/20000
        else:
            assert .61 < on < .63


if __name__ == '__main__':
    main()
