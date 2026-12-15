"""Finite rectangular contacts in the detuned matched-pair model. See finite.md."""
from math import pi
import numpy as np
from scipy.linalg import expm

K = 16
E0 = .5
SPACING = .2/K
T = 2*pi/(K*SPACING)
UNIT = SPACING/2
U = np.ones(K)/np.sqrt(K)
V = np.zeros((K+1, K+1))
V[0, 1:] = V[1:, 0] = U


def check(x, y, atol=3e-11):
    np.testing.assert_allclose(x, y, atol=atol, rtol=0.)


def work_law(C, units):
    """Invert the characteristic polynomial of the endpoint free-energy change."""
    size = 256
    assert max(units.clip(min=0).sum(), -units.clip(max=0).sum()) < size//2
    phase = 2j*pi*np.outer(np.arange(size)/size, units)
    char = np.linalg.det(np.eye(K) + np.expm1(phase)[:, :, None]*C)
    prob = np.fft.fft(char)/size
    check(prob.imag, 0.)
    p = prob.real
    support = np.fft.fftfreq(size, d=1/size)
    assert p.min() > -3e-12
    check(p.sum(), 1.)
    check(p[(support > units.clip(min=0).sum()) |
            (support < units.clip(max=0).sum())], 0.)
    return p, UNIT*support


def simulate(theta, sep, tau, shift=0):
    """Energies measured relative to E0. Work includes unused donor energy."""
    assert 0 <= tau <= sep and shift in (-1, 0, 1)
    units = 2*np.arange(K) - K + 1 + shift
    delta = units*UNIT
    h = np.diag(np.r_[0., tau*delta]) + theta*V
    gate = expm(-1j*h)
    check(gate.conj().T @ gate, np.eye(K+1))
    r = np.linalg.norm(gate[1:, 0])**2
    assert r <= np.sin(theta)**2 + 1.e-12
    # An independent evolution retains all donors, using occupied orbital columns.
    e, vec = np.linalg.eigh(h)
    pulse = (vec*np.exp(-1j*e)) @ vec.T
    orbitals = np.vstack((np.eye(K), np.zeros((K, K)))).astype(complex)
    idle = np.exp(-1j*(sep-tau)*delta)
    C = np.zeros((K, K), complex)
    B = np.eye(K, dtype=complex)
    switch = 0.
    for j in range(K):
        initial = np.zeros_like(gate)
        initial[0, 0], initial[1:, 1:] = 1., C
        after = gate @ initial @ gate.conj().T
        if tau:
            # Switch-on expectation is zero for every fresh donor.
            check(np.trace(V @ initial), 0.)
            switch -= (theta/tau)*np.trace(V @ after).real
        C = idle[:, None]*after[1:, 1:]*idle.conj()
        B = (idle[:, None]*gate[1:, 1:]) @ B
        check(C, np.eye(K)-B @ B.conj().T)
        loc = np.r_[j, K:2*K]
        orbitals[loc] = pulse @ orbitals[loc]
        orbitals[K:] *= idle[:, None]
        if shift == 0:
            check(C[::-1, ::-1], C.conj())
            check(delta @ np.diag(C), 0.)
        if tau:
            check(switch, delta @ np.diag(C))
    check(orbitals.conj().T @ orbitals, np.eye(K))
    check(C, orbitals[K:] @ orbitals[K:].conj().T)
    mean = np.trace(C).real
    donors = np.linalg.norm(orbitals[:K])**2
    check(donors+mean, K)
    work = delta @ np.diag(C).real
    check(E0*donors + (E0+delta) @ np.diag(C), K*E0 + work)
    # Second moment by a direct Slater determinant contraction on all modes.
    energies = E0 + np.r_[np.zeros(K), delta]
    weighted = energies[:, None]*orbitals
    variance = np.linalg.norm(weighted - orbitals @ (orbitals.conj().T @ weighted))**2
    p, w = work_law(C, units)
    check(p @ w, work)
    check(p @ ((w-work)**2), variance)
    if shift == 0:
        check(p[1:], p[:0:-1])
    if sep == T and tau == 0:
        check(C, np.eye(K)*np.sin(theta)**2)
    if sep == 0:
        check(mean, 1-np.cos(theta)**(2*K))
    assert 1-(1-r)**K-2e-12 <= mean <= K*r+2e-12
    return np.array([r, mean, donors, work, np.sqrt(variance), 1-p[0]])


def short_pulse():
    """Verify the first derivative in the ordered Fourier basis."""
    d = UNIT*(2*np.arange(K)-K+1)
    fourier = np.exp(1j*T*np.outer(d, np.arange(K)))/np.sqrt(K)
    check(fourier.conj().T @ fourier, np.eye(K))
    target = 1j*(1-4/pi)*np.triu(fourier.conj().T @ (d[:, None]*fourier), 1)
    coeff = K/2*(1-4/pi)**2*np.mean(d*d)
    check(np.linalg.norm(target)**2, coeff)

    def block(tau):
        gate = expm(-1j*(np.diag(np.r_[0., tau*d]) + pi/2*V))
        step = np.exp(-1j*(T-tau)*d)[:, None]*gate[1:, 1:]
        # Remove final free phase and rotate to the Fourier basis.
        B = np.exp(1j*K*T*d)[:, None]*np.linalg.matrix_power(step, K)
        return fourier.conj().T @ B @ fourier, abs(gate[0, 0])**2

    def derivative(t):
        return (block(t)[0]-block(-t)[0])/(2*t)

    check((4*derivative(.025)-derivative(.05))/3, target, 2e-10)
    print('small duration coefficient', coeff)
    for t in (1., .5, .25, .125):
        B, miss = block(t)
        value = np.linalg.norm(B)**2/t**2
        print('duration, sweep deficit / duration^2, single miss / duration^4',
              t, value, miss/t**4)
    # The next term of the sweep is generally cubic in duration.
    # Cancel the linear remainder in the scaled deficit by extrapolation.
    scaled = [np.linalg.norm(block(t)[0])**2/t**2 for t in (.25, .125)]
    check(2*scaled[1]-scaled[0], coeff, 2e-9)
    check(miss/t**4, (np.mean(d*d)*(1-pi/4)/(pi/2)**2)**2, 1e-12)

    # Timing corrections t_j=j*T+b_j*tau, including a nonuniform test.
    index = np.arange(K)
    lag = index[None, :] - index[:, None]
    base = 1-4/pi
    optimal = 2*base/K
    weights = abs(np.triu(fourier.conj().T @ (d[:, None]*fourier), 1))**2
    lap = weights+weights.T
    check(weights[0, 1:], SPACING**2/(4*np.sin(pi*index[1:]/K)**2))
    residual = weights*(base - optimal*lag)
    check(residual.sum(axis=0), residual.sum(axis=1))
    assert np.linalg.eigvalsh(np.diag(lap.sum(axis=1))-lap)[1] > 0
    adjusted = (weights*(base-optimal*lag)**2).sum()
    assert 0 < adjusted < coeff

    def shifted(t, b):
        S = expm(-1j*(np.diag(np.r_[0., t*d]) + pi/2*V))[1:, 1:]
        A = np.exp(1j*t*d)[:, None]*S
        B = np.eye(K)
        for start in index*T+b*t:
            phase = np.exp(1j*start*d)
            B = (phase[:, None]*A*phase.conj()) @ B
        return fourier.conj().T @ B @ fourier

    for b in (index*optimal, .7*np.sin(index*1.31)):
        direction = (base+b[:, None]-b[None, :])*target/base
        dt = .01
        first = (shifted(dt, b)-shifted(-dt, b))/(2*dt)
        second = (shifted(dt/2, b)-shifted(-dt/2, b))/dt
        check((4*second-first)/3, direction, 2e-10)
    print('optimal first-order timing slope, deficit coefficient', optimal, adjusted)
    for duty in (.1, .5, .9):
        tau = T*duty
        result = simulate(pi/2, T+optimal*tau, tau)
        check(K-result[1], np.linalg.norm(shifted(tau, index*optimal))**2)
        unadjusted = simulate(pi/2, T, tau)
        assert result[1] > unadjusted[1]
        print('duration/T, original mean, retimed mean, retimed work sd',
              duty, unadjusted[1], result[1], result[4])

    # When separations are shortened, broadening the pulse can help.
    P = np.outer(U, U)
    drift = np.diag(np.exp(-1j*d*T/4))
    base = drift @ (np.eye(K)-P)
    slope = 1j*drift @ ((1-2/pi)*P*d - 2/pi*d[:, None]*P)
    B = np.linalg.matrix_power(base, K)
    grad = sum(np.linalg.matrix_power(base, j) @ slope
               @ np.linalg.matrix_power(base, K-1-j) for j in range(K))
    increase = -2*np.vdot(B, grad).real
    print('compressed mean derivative at zero duration', increase)
    assert increase > 0
    eps = .001
    secant = (simulate(pi/2, T/4, eps)[1]-simulate(pi/2, T/4, 0.)[1])/eps
    check(secant, increase, 1.e-5)


def show(x):
    return '0' if abs(x) < 1.e-12 else f'{x:.10g}'


def main():
    print('theta/pi sep/T duty offset_units single_prob pairs donors mean_work work_sd Pr_nonzero')
    for theta in (pi/64, pi/2):
        for factor in (1., .25, 1/16, 0.):
            duties = (0., .1, .5, 1.) if factor else (0.,)
            if factor == .25:
                duties = (0., .1, .4, .5, 1.)
            for duty in duties:
                out = simulate(theta, T*factor, T*factor*duty)
                print(theta/pi, factor, duty, 0, *(show(x) for x in out))
        plus = simulate(theta, T, T/2, 1)
        minus = simulate(theta, T, T/2, -1)
        check(plus, minus*np.array([1., 1., 1., -1., 1., 1.]))
        assert plus[3] > 0
        for sign, row in [(1, plus), (-1, minus)]:
            print(theta/pi, 1., .5, sign, *(f'{x:.10g}' for x in row))
    short_pulse()


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
