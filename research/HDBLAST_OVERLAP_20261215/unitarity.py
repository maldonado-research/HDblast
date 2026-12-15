"""Check the collective waveform obstruction and common-channel examples."""

from fractions import Fraction as Q
from math import exp, log, pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.special import roots_legendre


def collective_test():
    """Exact Rayleigh quotient, followed by floating-point diagnostic checks."""
    n, step = 54, Q(10000, 53)
    p = Q(99, 100)
    # Worst phase still allows every two-column survivor completion.
    assert (2-p)**2 < (1-p)**2 * (1+step**2)
    # Unit-modulus z=(99+20i)/101. Recurrence uses integer complex powers.
    real, imag = 1, 0
    rayleigh = Q(1)
    for k in range(1, n):
        real, imag = 99*real-20*imag, 20*real+99*imag
        x = k*step
        rayleigh += Q(2*(n-k), n*101**k) * (real+x*imag)/(1+x*x)
    assert Q('1.0147678') < rayleigh < Q('1.014769')
    assert 1/rayleigh < Q('0.98545')
    assert p*rayleigh > Q('1.00462')
    assert p*rayleigh > (1+Q('0.00230'))**2
    print(f"Rayleigh quotient {float(rayleigh):.12f}, "
          f"necessary emission cap {float(1/rayleigh):.12f}")

    T = log(100)
    d = (np.arange(n)-(n-1)/2)*float(step)
    freqs = d[None, :] - d[:, None]
    C = 1/(1+1j*freqs)
    G = C * (-np.expm1(-(1+1j*freqs)*T))
    z = (99+20j)/101
    x = z**np.arange(n)/sqrt(n)
    np.testing.assert_allclose(x.conj()@C@x, float(rayleigh), rtol=1e-13)
    assert (x.conj()@G@x).real >= float(p*rayleigh)
    eigenvalue = np.linalg.eigvalsh(G)[-1]
    assert eigenvalue > float(p*rayleigh)
    assert np.max(abs(G-float(p)*np.eye(n))) < 1-float(p)
    # In contrast, the collective dynamics has a consistent survival matrix.
    K = expm((-1j*np.diag(d)-np.ones((n, n))/2)*T)
    loss = np.eye(n)-K.conj().T@K
    low, high = np.linalg.eigvalsh(loss)[[0, -1]]
    assert 0 < low <= high < 1
    mean = 1 + 2/n*sum((n-k)/(k*float(step))**2 for k in range(1, n))
    print(f"54 labels at log(100), trial peak {eigenvalue:.10f}, "
          f"coherent mean emission {loss.trace().real/n:.10f}, mean lifetime {mean:.10f}")


def interval(n, start, end):
    x, w = roots_legendre(n)
    return start+(end-start)*(x+1)/2, w*(end-start)/2


def two_labels():
    """At unit frequency separation, compare amplitudes, time and frequency."""
    T = log(100)
    d = np.array([-.5, .5])
    L = np.ones(2)
    A = -1j*np.diag(d)-np.outer(L, L)/2
    K = expm(A*T)
    t, weights = interval(48, 0, T)
    out = np.array([L@expm(A*s) for s in t])
    closed = np.exp(-t[:, None]/2)*(1-t[:, None]*(.5+1j*d))
    np.testing.assert_allclose(out, closed, atol=2e-14)
    gram = out.conj().T@(out*weights[:, None])
    np.testing.assert_allclose(gram+K.conj().T@K, np.eye(2), atol=3e-14)
    p = 1-exp(-T)*(1+T*T/2)
    c = exp(-T)*(T-1j*T*T/2)
    np.testing.assert_allclose(gram, [[p, c], [c.conjugate(), p]], atol=3e-14)
    print(f"Two labels at log(100), emission {p:.10f}, "
          f"conditional optimal success {(1+sqrt(1-abs(c/p)**2))/2:.10f}")

    # Evaluate Fourier amplitudes from the resolvent at positive and negative
    # detunings. Integrate each half-line via omega = tan(theta)/2.
    angle, w = interval(48, 0, pi/2)
    w = w/(4*pi*np.cos(angle)**2)
    omega = np.tan(angle)/2
    gram = np.zeros((2, 2), complex)
    best = 0.
    for sign in (-1, 1):
        freq = sign*omega
        amp = np.array([-L@np.linalg.inv(A+1j*x*np.eye(2)) for x in freq])
        analytic = -1j*(freq[:, None]+d)/(.5-1j*freq[:, None])**2
        np.testing.assert_allclose(amp, analytic, atol=2e-14)
        gram += amp.conj().T@(amp*w[:, None])
        best += .5*(w@(abs(amp)**2).max(axis=1))
    np.testing.assert_allclose(gram, np.eye(2), atol=3e-14)
    assert abs(best-(.5+1/pi)) < 5e-14
    print(f"Frequency-only optimal success {best:.10f}")


def finite_band(n):
    """Discretize an actual bounded-band Hamiltonian with three parent labels."""
    d = np.array([-.5, .1, .7])
    u = np.array([1., .9, 1.1])
    omega, weights = interval(n, -6, 6)
    g = np.sqrt(weights/(2*pi))
    B = np.outer(g, u)
    H = np.block([[np.diag(d), B.T], [B, np.diag(omega)]])
    T = 3.2
    exact = expm(-1j*T*H)[:, :3]
    K, E = exact[:3], exact[3:]
    # Reconstruct emitted amplitudes independently from the parent history.
    energies, vectors = np.linalg.eigh(H)
    time, w = interval(64, 0, T)
    S = vectors[:3]
    drive = np.exp(-1j*np.outer(time, energies))@((u@S)[:, None]*S.T)
    phases = np.exp(-1j*np.outer(omega, T-time))
    from_drive = -1j*g[:, None]*(phases@(w[:, None]*drive))
    np.testing.assert_allclose(E, from_drive, atol=4e-13, rtol=0)
    G = E.conj().T@E
    np.testing.assert_allclose(G+K.conj().T@K, np.eye(3), atol=4e-13, rtol=0)
    assert abs(G[0, 1]) > .01
    return G


if __name__ == "__main__":
    collective_test()
    two_labels()
    small, large = finite_band(48), finite_band(72)
    change = np.max(abs(small-large))
    assert change < 5e-12
    print(f"Finite band, maximum Gram change on refinement {change:.3g}")
