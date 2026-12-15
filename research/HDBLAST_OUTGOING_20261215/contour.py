"""Exploratory outgoing flux at K=E=5, using a continuum chain and a finite x basis.

At each real energy check the optical identity. At the finest resolution
also sum the open channels found from the spatial bound states.
"""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.linalg import eigh, solve
from scipy.optimize import brentq
from scipy.special import roots_legendre

K, E, L, OMEGA, DELTA = 5., 5., 9.7, 8., .125
MASS2 = 4*K
K_IN = np.sqrt(MASS2*E)
Q = np.array([0, 2, 1, 1, 2])
WEIGHT = 1-OMEGA**-2


def forms(s, ell, n):
    # Normalized shifted Legendre polynomials. Use real column coordinates.
    degrees = np.arange(n)
    right = np.sqrt((2*degrees+1)/L)
    left = right*(-1)**degrees
    low = np.minimum.outer(degrees, degrees)
    stiff = (2/L)*np.outer(right, right)*low*(low+1)
    stiff[(degrees[:, None]+degrees) % 2 != 0] = 0
    ends = np.outer(left, left)+np.outer(right, right)
    c = np.zeros((5, 5))
    c[2:4, :2] = np.sqrt(2)*np.array([[1, s], [0, np.sqrt(1-s*s)]])
    c = c+c.T
    d = -DELTA*np.diag(Q)-c
    d[1, 4] = d[4, 1] = ell
    h = np.kron(np.eye(n), d)+np.kron(stiff/MASS2, np.eye(5))
    return left, right, ends, h, 2*np.kron(np.eye(n), c)


def spatial_residues(h, ends, left, right, current, verbose):
    """Real negative energy poles of the Galerkin spatial Green function."""
    bottom, top = E-OMEGA-1/OMEGA-2, E-OMEGA-1/OMEGA+2
    entries = []
    for parity in (0, 1):
        use = np.arange(len(left))[parity::2]
        index = (5*use[:, None]+np.arange(5)).ravel()
        block = h[np.ix_(index, index)]
        edge = ends[np.ix_(use, use)]

        def matrix(beta):
            surface = np.sqrt((-DELTA*Q-beta)/MASS2)
            a = block+np.kron(edge, np.diag(surface))
            a.flat[::len(a)+1] -= beta
            return a

        assert np.linalg.eigvalsh(matrix(bottom))[0] > 0
        last = np.linalg.eigvalsh(matrix(top))
        assert np.min(abs(last)) > 1e-6
        for k in np.flatnonzero(last < 0):
            def eigen(beta):
                return eigh(matrix(beta), subset_by_index=[k, k], eigvals_only=True)[0]
            root = brentq(eigen, bottom, top, xtol=2e-13)
            y = eigh(matrix(root), subset_by_index=[k, k])[1][:, 0]
            assert np.linalg.norm(matrix(root) @ y) < 1e-9
            decay = np.sqrt(MASS2*(-DELTA*Q-root))
            exterior = sum(abs(b[use] @ y.reshape(-1, 5))**2 for b in (left, right))
            mass = 1+np.sum(exterior/(2*decay))
            amplitude = y @ current[index]/np.sqrt(mass)
            cosk = (E-root-OMEGA-1/OMEGA)/2
            assert -1 < cosk < 1
            spectral = np.sqrt(1-cosk*cosk)/(OMEGA**2+2*OMEGA*cosk+1)
            flux = (MASS2/K_IN)*spectral*abs(amplitude)**2
            entries.append((root, flux))
    if verbose:
        for b, flux in sorted(entries):
            print('  beta %+.10f  flux %.11g' % (b, flux))
    assert entries
    return sum(u[1] for u in entries), len(entries)


def compute(s, ell, n, order, arc, residues=False, verbose=False):
    left, right, ends, h, v = forms(s, ell, n)
    identity = np.eye(5*n)

    def resolvent(z):
        impedance = -1j*np.sqrt((z+DELTA*Q+0j)/MASS2)
        a = h+np.kron(ends, np.diag(impedance))
        a.flat[::len(a)+1] -= z
        return solve(a, identity, assume_a='sym')

    source = (-2j*K_IN/MASS2)*np.kron(left, np.eye(5)[0])
    r0 = resolvent(E)
    rc = np.zeros_like(r0)
    x, weights = roots_legendre(order)
    total = 0j
    for u, du in zip((x+1)*np.pi/2, weights*np.pi/2):
        k = u+1j*arc*np.sin(u)
        dk = du*(1+1j*arc*np.cos(u))
        c = np.cos(k)
        measure = dk*(2/np.pi)*np.sin(k)**2/(OMEGA**2+2*OMEGA*c+1)
        total += measure
        rc += measure*resolvent(E-(OMEGA+1/OMEGA+2*c))
    assert abs(total+WEIGHT-1) < 1e-11
    g = WEIGHT*r0+rc
    f = solve(identity+g@v, np.sqrt(WEIGHT)*(r0@source), assume_a='gen')
    j = v@f
    assert np.linalg.norm(f+g@j-np.sqrt(WEIGHT)*(r0@source)) < 1e-9
    ground = (r0@(source-np.sqrt(WEIGHT)*j)).reshape(n, 5)
    rays = np.array([left@ground-np.eye(5)[0], right@ground])
    reflected, transmitted = (np.sqrt(1+DELTA*Q/E)*abs(rays)**2).sum(axis=1)
    optical = np.vdot(j, rc@j).imag*MASS2/K_IN
    loss = 1-reflected-transmitted
    assert abs(loss-optical) < 1e-10 and loss > 0
    if residues:
        direct, count = spatial_residues(h, ends, left, right, j, verbose)
        if verbose:
            print('  open modes', count, 'deficit minus residue sum %.4g' % (loss-direct))
        assert abs(loss-direct) < 2e-10
    return np.array([reflected, transmitted, loss])


def main():
    print('s ell n quadrature arc reflected transmitted internal')
    estimates = {}
    for s in (.75, .25):
        for ell in (0, 1):
            values = []
            for n, m, a in ((80, 64, .60), (90, 80, .85), (98, 96, .48)):
                res = compute(s, ell, n, m, a, residues=(n == 98), verbose=True)
                print(s, ell, n, m, a, *('%.12f' % u for u in res), flush=True)
                values.append(res)
            drift = np.max(abs(values[:-1]-values[-1]))
            assert drift < 1e-8
            print('  peak change vs last %.4g' % drift)
            estimates[s, ell] = values[-1]
    for s in (.75, .25):
        assert 0 < estimates[s, 1][2] < estimates[s, 0][2] < .003
    return estimates


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
