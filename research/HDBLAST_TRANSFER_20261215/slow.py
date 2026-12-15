"""Fixed-dephasing weak-link bound. Run python3 -I -B slow.py."""
from fractions import Fraction as Q
from math import exp, expm1, factorial, sqrt

import numpy as np
from scipy.linalg import expm


def rational_check():
    # Explicit upper bounds at nu=1, with no floating point in this part.
    eta = Q(16, 29)
    assert (4+eta)/(4-eta) < Q(6, 5)**2
    B = Q(6, 5)*(4+eta)/eta
    kappa = Q(3, 2)
    assert B == Q(99, 10)
    assert Q(7, 8)**2 > Q(3, 4) and Q(3, 2)**2 > 2
    C = 4+2*B*(Q(7, 8)+2/kappa)
    assert C < 48 and C/2+Q(3, 2)*B < 39
    # Terms beyond degree five have successive ratio at most 1/4.
    terms = [kappa**j/factorial(j) for j in range(6)]
    assert Q(22, 5) < sum(terms)
    assert sum(terms[:5])+terms[5]*Q(4, 3) < Q(9, 2)
    err = Q(39, 10_000)
    assert (1-Q(5, 22))/10-err > Q(73, 1000)
    assert (1-(1-Q(2, 9))/kappa)/10-err > Q(44, 1000)


def generator(nu, ell):
    # Row-major vectorization, in a different order from the proof.
    # State order: empty, first, second, both, redirected.
    H = np.zeros((5, 5))
    for i, j in ((0, 1), (0, 2), (1, 3), (2, 3)):
        H[i, j] = H[j, i] = 1.
    H[3, 4] = H[4, 3] = ell
    I = np.eye(5)
    return (-1j*(np.kron(H, I)-np.kron(I, H))
            - nu*np.diag((1-I).ravel()))


def direct(nu, ell, x):
    # Integrate the fraction and redirected probability along the same path.
    G = np.zeros((27, 27), dtype=complex)
    G[:25, :25] = x*generator(nu, ell)
    G[25, :25] = np.diag([0., .5, .5, 1., 1.]).ravel()
    G[26, 24] = 1.
    result = expm(G)[:, 0]
    rho = result[:25].reshape(5, 5)
    assert abs(np.trace(rho)-1) < 1e-9
    assert np.linalg.norm(rho-rho.conj().T) < 1e-9
    assert np.linalg.eigvalsh(rho).min() > -1e-9
    final = G[25:, :25] @ result[:25]
    return np.r_[final.real, result[25:].real]


def constants(nu):
    eta = 16*nu/(28+nu**2)
    B = sqrt((4+eta)/(4-eta))*(4+eta)/eta
    k = 2.5*(nu**2+2)/(nu*(nu**2+4))
    C = 4/nu**2 + (2*B/nu)*(sqrt(3)/2+2/(nu*k))
    return k, C, C/2+sqrt(2)*B/nu


def compare(nu, ell, x):
    k, C, K = constants(nu)
    t = k*ell**2*x
    gains = direct(nu, ell, x)-direct(nu, 0., x)
    predicted = np.array([1-exp(-t), 1-exp(-t),
                          1+expm1(-t)/t, 1+expm1(-t)/t]) / [10, 5, 10, 5]
    assert np.all(abs(gains-predicted) < ell**2*np.array([K, C, K, C])+1e-9)
    return gains, predicted


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rational_check()
    print("nu, ell, tau, final gain, approximation, averaged gain, approximation")
    for nu in (.5, 1., 3.):
        for ell in (.04, .02, .01):
            for tau in (.0001, .1, 1., 3.):
                gains, pred = compare(nu, ell, tau/ell**2)
                if tau == 1.:
                    print(nu, ell, tau, *(f"{z:.9f}" for z in
                                          (gains[0], pred[0], gains[2], pred[2])))
                if (nu, ell, tau) == (1., .01, 1.):
                    assert gains[0] > .073 and gains[2] > .044
        # Independent slow eigenvalue of the unaugmented full generator.
        ell = .001
        eigen = sorted(np.linalg.eigvals(generator(nu, ell)), key=abs)
        assert abs(eigen[0]) < 1e-12 and abs(eigen[1].imag) < 1e-12
        rate = -eigen[1].real/ell**2
        assert abs(rate-constants(nu)[0]) < 1e-4
        print("Slow rate / ell^2, limit", rate, constants(nu)[0])


if __name__ == "__main__":
    main()
