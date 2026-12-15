"""Check the half-line spectrum, flip visibility and boundary equation.

NumPy and SciPy. Use python3 -I -B bath.py with assertions enabled.
The return bounds use exact fractions. Other checks use floating point.
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as F
import math
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.special import j1, roots_legendre


def quadrature(length, n):
    x, w = roots_legendre(n)
    return (length/2)*(1+x), (length/2)*w


def chain(omega, n):
    """Sites 0,...,n. Units b = lambda = 1."""
    assert omega > 2
    return np.r_[0., np.full(n, omega)], np.ones(n)


def spectral_data(omega):
    """k-space continuum quadrature for the endpoint spectral measure."""
    k, w = quadrature(np.pi, 384)
    e = omega + 2*np.cos(k)
    mass = w*(2/np.pi)*np.sin(k)**2/(1+omega**2+2*omega*np.cos(k))
    return e, mass


def return_bounds(t):
    """Enclose |C(t)|^2 at Omega=3 from integer moments on the half-line."""
    # Q=3*(H_+-E_g) has diagonal (1,10,10,...) and hopping 3.
    z, order = F(8,9), 96
    v = [1]
    parts = [1-4*z, F(0)]
    for k in range(order):
        parts[k%2] += (-1)**((k+1)//2)*4*z*v[0]*(t/3)**k/math.factorial(k)
        v = [(1 if i == 0 else 10)*x + 3*(left+right)
             for i,(x,left,right) in enumerate(zip(v,[0]+v,v[1:]+[0]))]+[3*v[-1]]
    err = 4*z*(16*t/3)**order/math.factorial(order)
    value, radius = sum(x*x for x in parts), err*(2+err)
    assert radius < F(1,10**29)
    print(f"Return at t={t}: {float(value):.12f}, error before display < 1e-29")
    return value-radius, value+radius


def paths():
    """Six factors in nonchronological order. Compare with explicit vectors."""
    from itertools import combinations
    omega = 3.
    eg, z = -1/omega, 1-omega**-2
    diag, bonds = chain(omega, 96)
    e, v = eigh_tridiagonal(diag, bonds)
    # In the eigenbasis R(t)=2|w(t)><w(t)|-I. Start in the ground state.
    u = np.eye(len(e), dtype=complex)[0]
    times = (0., 1., 3., 9.7, 2., .5)
    for t in times:
        w = v[0]*np.exp(1j*(e-eg)*t)
        u = 2*w*np.vdot(w, u)-u
    band, mass = spectral_data(omega)

    def lag_kernel(dt):
        echo = (2*z-1)**2+4*z*(np.exp(-1j*(band-eg)*dt)@mass)
        return 1 + (echo-1)/(4*z)

    n = len(times)
    result = (-1)**n
    for m in range(1, n+1):
        for sel in combinations(times, m):
            term = (-1)**(n-m)*2**m*z
            for a, b in zip(sel, sel[1:]):
                term *= lag_kernel(b-a)
            result += term
    print(f"Six-factor overlap residual: {abs(result-u[0]):.2g}")
    assert abs(result-u[0]) < 1e-11


def spectrum(omega):
    eg, z = -1/omega, 1-omega**-2
    m = 2*z-1
    e, mass = spectral_data(omega)
    assert abs(z+sum(mass)-1) < 2e-13
    assert abs(z*eg+mass@e) < 2e-13
    assert abs(z*eg**2+mass@(e**2)-1) < 2e-13
    # First and second moments of the excitation energy after a spin flip.
    assert abs(4*z*(mass@(e-eg))+4*z*eg) < 2e-13
    assert abs(4*z*(mass@((e-eg)**2))-4*z*(1+eg**2)) < 2e-13

    # Two conditional Hamiltonians in the original chain basis.
    diag, bonds = chain(omega, 256)
    en, vec = eigh_tridiagonal(diag, bonds)
    g = vec[:, 0]*np.sign(vec[0, 0])
    assert np.linalg.norm(g-math.sqrt(z)*eg**np.arange(len(g))) < 2e-13
    assert abs(en[0]-eg) < 2e-13
    assert en[1] > omega-2 and en[-1] < omega+2
    bonds[0] = -1
    flipped, modes = eigh_tridiagonal(diag, bonds)
    assert abs(abs(modes[:, 0]@g)-m) < 2e-13
    t = np.arange(481)/20
    x = np.exp(-1j*np.outer(t, e-eg))@mass
    predicted = m*m + 4*z*x
    direct = np.exp(-1j*np.outer(t, flipped-en[0]))@((modes.T@g)**2)
    error = np.max(abs(predicted-direct))
    assert error < 1e-11
    # An upward excursion in the return probability between sampled times.
    prob = abs(direct)**2
    rebound = np.max(prob-np.minimum.accumulate(prob))

    # Check the Bessel equation for the endpoint, using the direct spectrum.
    def end(times):
        return np.exp(-1j*np.outer(times, en))@(vec[0]**2)

    T = 9.7
    u, weights = quadrature(T, 128)
    derivative = np.dot(-1j*en*np.exp(-1j*en*T), vec[0]**2)
    kernel = np.exp(-1j*omega*u)*j1(2*u)/u
    assert abs(derivative+weights@(kernel*end(T-u))) < 1e-11
    assert abs(predicted[194]-(1-4*z+4*z*np.exp(1j*eg*T)*end([T])[0])) < 1e-11
    print(f"Omega={omega:g}  E_g={eg:.10f}  m^2={m*m:.10f}  "
          f"flip cost={-4*z*eg:.10f}  |C(9.7)|^2={prob[194]:.10f}  "
          f"sampled rebound={rebound:.10f}  max amplitude error={error:.2g}")
    return rebound


number = np.array([0, 1, 1, 2, 2])


def operators(s, ell, delta):
    """Order: unconverted, family 1, family 2, both, redirected."""
    phase = s+1j*math.sqrt(1-s*s)
    c = np.zeros((5, 5), complex)
    c[1, 0], c[2, 0] = 1., phase
    c[3, 1], c[3, 2] = phase.conjugate(), 1.
    c += c.conj().T
    d = -delta*np.diag(number)
    d[3, 4] = d[4, 3] = ell
    return c, d


def finite(omega, n, c, d):
    diag, bonds = chain(omega, n)
    h = np.diag(diag)+np.diag(bonds, 1)+np.diag(bonds, -1)
    parity = np.diag(np.r_[1., -np.ones(n)])
    ham = (np.kron(h, np.eye(5))+np.kron(np.eye(n+1), d)
           + np.kron(parity, c))
    g = (-1/omega)**np.arange(n+1)
    eig, v = eigh(ham)
    source = v.conj().T@np.kron(g/np.linalg.norm(g), np.eye(5)[0])
    return eig, v, source


def contrast(omega, s, delta, T, n=None):
    """Scattering-on minus off. n=None retains only the dressed ground."""
    values = []
    for ell in (0, 1):
        c, d = operators(s, ell, delta)
        if n is None:
            eig, v = eigh(d+(1-2/omega**2)*c)
            source = v[0].conj()
        else:
            eig, v, source = finite(omega, n, c, d)
        state = v@(np.exp(-1j*eig*T)*source)
        probabilities = (abs(state.reshape(-1, 5))**2).sum(axis=0)
        assert abs(probabilities.sum()-1) < 1e-12
        values.append(probabilities@number/2)
    return values[1]-values[0]


def projected_bound():
    """Prove the projected contrast is negative at (3, 3/4, 3/2, 117/10).

    In the real basis described in bath.md the matrix below applies
    36 times the projected Hamiltonian to scaled amplitudes.
    """
    def apply(x, ell):
        a, b, c, d, e = x
        return [56*b, 28*a-54*b+21*d, -54*c+7*d,
                42*b+98*c-108*d+36*ell*e, 36*ell*d-108*e]

    order = 224
    values = []
    for ell in (0, 1):
        # Horner recursion for exp(-i H T) through degree 223.
        # T/36=13/40. All entries share one denominator at each step.
        real, imag, den = [1, 0, 0, 0, 0], [0]*5, 1
        for k in range(order-1, 0, -1):
            den *= 40*k
            real, imag = ([13*x for x in apply(imag, ell)],
                          [-13*x for x in apply(real, ell)])
            real[0] += den
        weights = (0, 1, 7, 1, 1)  # observable includes squared basis scales
        values.append(F(sum(w*(r*r+i*i) for w, r, i in zip(weights, real, imag)),
                        den*den))
    err = F(6*117, 10)**order/math.factorial(order)
    radius = 2*err*(2+err)
    center = values[1]-values[0]
    assert F(-40666, 10**6) < center-radius < center+radius < F(-40665, 10**6)
    assert abs(float(center)-contrast(3., .75, 1.5, 11.7)) < 1e-12
    print(f"Projected contrast: {float(center):.12f}, radius before display {float(radius):.2g}")


def projection():
    print("Omega delta T s   full   projected")
    error = 0.
    for omega in (3., 8.):
        for delta, T in ((0., 9.7), (.125, 9.7), (1.5, 11.7)):
            for s in (.75, .25):
                args = omega, s, delta, T
                full = contrast(*args, n=80)
                error = max(error, abs(full-contrast(*args, n=56)))
                approx = contrast(*args)
                print(f"{omega:g} {delta:g} {T:g} {s:g}  {full:+.8f}  {approx:+.8f}")
    print(f"Max contrast change from length 57 to 81: {error:.2g}")
    assert error < 1e-11


def boundary():
    """Five particle states, spin fixed by conversion parity, Omega=3.

    Obtain the boundary amplitude by direct finite-chain diagonalization.
    Substitute this trajectory in the half-line integral equation and
    check that it reconstructs the final boundary vector.
    """
    omega, n, T = 3., 64, 9.7
    eg, z = -1/omega, 1-omega**-2
    c, d = operators(.25, 1, 0.)
    a = d-c
    psi = np.eye(5)[0]
    eig, v, source = finite(omega, n, c, d)

    def endpoint(times):
        return (np.exp(-1j*np.outer(times, eig))*source)@v[:5, :].T

    u, weights = quadrature(T, 128)
    ea, va = eigh(a)
    free = math.sqrt(z)*np.exp(-1j*eg*T)*va@(
        np.exp(-1j*ea*T)*(va.conj().T@psi))
    band, mass = spectral_data(omega)
    lag = T-u
    G = np.exp(-1j*np.outer(lag, band))@mass+z*np.exp(-1j*eg*lag)
    integrand = (endpoint(u)@c.T@va.conj())*np.exp(-1j*np.outer(lag, ea))
    recovered = free-2j*va@((weights*G)@integrand)
    err = np.linalg.norm(endpoint([T])[0]-recovered)
    assert err < 1e-11
    print(f"Boundary equation residual at T=9.7: {err:.2g}")


def sensitivity():
    """Check the finite-difference adjoint formula using two-level channels."""
    T, w, s, delta = 11.7, 8/9, .75, 1.5
    gaps = (3., 3.00001)
    ground = np.sqrt([w, 1-w])
    excited = np.eye(2)-np.outer(ground, ground)
    obs = (number-1)/2  # centered
    t, wt = quadrature(T, 96)
    x, wx = quadrature(1., 96)
    u = t[:, None]*x
    lag = t[:, None]-u
    diff = (1-w)*(np.exp(-1j*gaps[1]*lag)-np.exp(-1j*gaps[0]*lag))
    changes = []
    for ell in (0, 1):
        c, d = operators(s, ell, delta)
        ea, va = eigh(d-c)
        motion = (va*np.exp(-1j*np.outer(T-t, ea))[:, None, :])@va.conj().T
        mt = (motion.conj().transpose(0, 2, 1)*obs)@motion
        means, dual, driving = [], [], []
        for gap in gaps:
            h = (np.kron(gap*excited, np.eye(5))+np.kron(np.eye(2), d)
                 + np.kron(np.diag([1., -1.]), c))
            e, v = eigh(h)
            src = v.conj().T@np.kron(ground, np.eye(5)[0])
            end = v@(np.exp(-1j*e*T)*src)
            target = np.tile(obs, 2)*end
            means.append(np.vdot(end, target).real)
            f = np.exp(-1j*np.outer(t, e))@(v[:5]*src).T
            y = np.exp(-1j*np.outer(t-T, e))@(v[:5]*(v.conj().T@target)).T
            dual.append(1j*(y@c.T-np.einsum("tij,tj->ti", mt, f@c.T)))
            fu = np.exp(-1j*u[..., None]*e)@(v[:5]*src).T
            advected = ((fu@c.T@va.conj())*np.exp(-1j*lag[..., None]*ea))@va.T
            driving.append(-2j*np.einsum("tu,tui->ti", t[:, None]*wx*diff, advected))
        from_integral = 2*sum(np.vdot(dual[i], wt[:, None]*driving[1-i]).real
                              for i in (0, 1))
        changes.append(means[1]-means[0])
        assert abs(changes[-1]-from_integral) < 1e-12
    contrast_change = abs(changes[1]-changes[0])
    amplitude_error = 4*w*(1-w)*T*(gaps[1]-gaps[0])
    bound = 2*(2+2*s)*T*T*amplitude_error/w
    assert 1e-9 < contrast_change < bound
    print(f"Two-level check: contrast change {contrast_change:.6g}, bound {bound:.6g}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert spectrum(3.) > .01
    spectrum(8.)
    assert return_bounds(F(1))[1] < F(148,1000)
    assert return_bounds(F(11,4))[0] > F(432,1000)
    paths()
    boundary()
    projection()
    projected_bound()
    sensitivity()
