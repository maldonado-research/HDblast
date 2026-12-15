"""Fock-space check of shared-mode collisions, without intermediate traces."""
from itertools import product
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply


def fermions(count):
    """Order ell, a_1,...,a_N, d_1,...,d_N. Leftmost bit is most significant."""
    z = sp.diags([1., -1.], format='csr')
    lower = sp.csr_matrix([[0., 1.], [0., 0.]])
    ops = []
    prefix = sp.eye(1, format='csr')
    for j in range(count):
        tail = sp.eye(2**(count-j-1), format='csr')
        ops.append(sp.kron(prefix, sp.kron(lower, tail), format='csr'))
        prefix = sp.kron(prefix, z, format='csr')
    identity = sp.eye(2**count, format='csr')
    for i, a in enumerate(ops):
        for j, b in enumerate(ops):
            assert (a@b + b@a).nnz == 0
            assert (a@b.T + b.T@a - (i == j)*identity).nnz == 0
    return ops


def system(n):
    ops = fermions(2*n + 1)
    ell = ops[0]
    size = ell.shape[0]
    occupation = np.stack([(a.T@a).diagonal() for a in ops])
    fermion = np.tile(occupation.sum(axis=0), n+1)
    donors = np.tile(occupation[1:n+1].sum(axis=0), n+1)
    boson = np.repeat(np.arange(n+1), size)
    imbalance = boson - (fermion - donors)
    energy = .5*donors + .25*(boson + fermion - donors)
    active = np.flatnonzero((imbalance == 0) & (fermion <= n))

    def checked(operator):
        # Prove invariance on the entire truncated space before restricting.
        rows, cols = operator.nonzero()
        for observable in (fermion, imbalance, energy):
            assert np.array_equal(observable[rows], observable[cols])
        return operator[active, :][:, active].tocsr()

    bdag = sp.diags(np.sqrt(np.arange(1, n+1)), -1, format='csr')
    gates = []
    for j in range(n):
        a, d = ops[j+1], ops[n+j+1]
        plus = checked(sp.kron(bdag, a@ell.T, format='csr'))
        transfer = checked(sp.kron(sp.eye(n+1), d.T@ell, format='csr'))
        gates.append((plus, transfer))
    bits = np.array(list(product((0, 1), repeat=n)))
    initial = np.arange(2**n) << n
    rows = np.searchsorted(active, initial)
    assert np.array_equal(active[rows], initial)
    states = np.zeros((len(active), len(bits)), complex)
    states[rows, np.arange(len(bits))] = 1.
    return bits, active, energy[active], states, gates


def reduced(states, active, n):
    # Keep a full matrix for the (boson,ell) subsystem for EACH donor pattern.
    full = np.zeros(((n+1)*2**(2*n+1), 2**n), complex)
    full[active] = states
    psi = full.reshape(2*(n+1), 4**n, 2**n).transpose(2, 0, 1).copy()
    return psi @ psi.conj().transpose(0, 2, 1)


def apply(op, state):
    return expm_multiply(op, state, traceA=0.)


def collide(law, occupied, theta):
    # Positive flux moves (m,0) -> (m+1,1). No transition from (0,1).
    m = np.sqrt(np.arange(1, law.shape[1]))
    imbalance = occupied*law[:, :-1, 0] - (1-occupied)*law[:, 1:, 1]
    flux = imbalance*np.sin(theta*m)**2
    current = 1j * (imbalance @ (m*np.sin(2*theta*m)/2))
    law[:, :-1, 0] -= flux
    law[:, 1:, 1] += flux
    return current


def drain(law, s):
    coherence = np.sqrt(s*(1-s))*law[:, :, 1].sum(axis=1)
    law[:, :, 0] += s*law[:, :, 1]
    law[:, :, 1] *= 1-s
    return coherence


def verify(model, theta, s, fractions):
    bits, active, energy, initial, gates = model
    states = initial.copy()
    n = bits.shape[1]
    phi = np.arcsin(np.sqrt(s))
    law = np.zeros((len(bits), n+1, 2))
    law[:, 0, 0] = 1.
    weights = np.array([np.where(bits, f, 1-f).prod(axis=1) for f in fractions])
    mixture = np.repeat(law[:1], len(fractions), axis=0)
    maxerr = 0.
    peak = np.zeros(3)  # collision coherence, drain coherence, reverse probability

    def check(observable, prediction):
        nonlocal maxerr
        actual = np.sum(states.conj() * (observable @ states), axis=0)
        rho = reduced(states, active, n)
        target = np.zeros_like(rho)
        idx = np.arange(2*(n+1))
        target[:, idx, idx] = law.reshape(len(bits), -1)
        mixed = (weights @ rho.reshape(len(bits), -1)).reshape(len(weights), len(idx), -1)
        expected = np.zeros_like(mixed)
        expected[:, idx, idx] = mixture.reshape(len(weights), -1)
        residuals = (actual - prediction, rho - target, mixed - expected,
                     states.conj().T @ states - np.eye(len(bits)),
                     energy @ np.abs(states)**2 - .5*bits.sum(axis=1))
        for residual in residuals:
            err = np.max(np.abs(residual))
            assert err < 1.e-12, err
            maxerr = max(maxerr, err)
        return np.max(np.abs(actual))

    for j, (plus, transfer) in enumerate(gates):
        before = law[:, :, 1].sum(axis=1)
        current = collide(law, bits[:, j:j+1], theta)
        collide(mixture, np.asarray(fractions)[:, None], theta)
        states = apply(-1j*theta*(plus + plus.T), states)
        peak[0] = max(peak[0], check(plus, current))
        peak[2] = max(peak[2], np.max(before-law[:, :, 1].sum(axis=1)))
        coherence = drain(law, s)
        drain(mixture, s)
        states = apply(phi*(transfer-transfer.T), states)
        peak[1] = max(peak[1], check(transfer, coherence))
    return maxerr, peak


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    n = 5
    model = system(n)
    settings = [(np.pi/64, s, [1., .5]) for s in (0., .001, .01, .1, 1.)]
    settings += [(np.pi/3, .37, [.37, .5]), (1.37, .63, [.08, .91]),
                 (np.pi/2, 0., [.5])]
    print('angle swap max_error peak_collision peak_transfer peak_reverse')
    for theta, s, fractions in settings:
        err, peak = verify(model, theta, s, fractions)
        if theta == np.pi/2:
            assert peak[2] > .999999999999
        elif theta > 1:
            assert min(peak) > .1
        print(f'{theta:.7f} {s:.3f} {err:.3g}', *(f'{v:.7f}' for v in peak))
