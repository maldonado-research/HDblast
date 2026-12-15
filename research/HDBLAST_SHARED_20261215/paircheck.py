"""Direct number-state test of the matched-pair covariance and count law.

Run python3 -I -B paircheck.py with NumPy. Three degenerate slots start empty.
Each pulse uses a fresh fermion with the same Bernoulli filling f. The free
evolution is removed at resonance. Complex pulse areas include all durations.
"""
import numpy as np


D = 3
N = 2**D
BITS = np.array(list(np.ndindex((2,)*D)))
COUNT = BITS.sum(axis=1)
TOL = 2.e-12


def tensor(items):
    a = np.eye(1)
    for item in items:
        a = np.kron(a, item)
    return a


def fermion(j):
    # The donor is mode zero. Slot fermions follow in increasing order.
    return tensor([np.diag([1., -1.])]*j + [np.array([[0., 1.], [0., 0.]])]
                  + [np.eye(2)]*(D-j))


def boson(j):
    # Include level two so that a spurious second creation would be visible.
    return tensor([np.eye(3)]*j + [np.diag([1., np.sqrt(2.)], 1)]
                  + [np.eye(3)]*(D-1-j))


def check(x, y):
    err = np.max(np.abs(x-y))
    if not err < TOL:
        raise AssertionError((err, x, y))
    return err


def matrices():
    """Build each donor interaction on (2**4)*(3**3) states before compression."""
    a = fermion(0)
    c = [fermion(j+1) for j in range(D)]
    b = [boson(j) for j in range(D)]
    size = 3**D
    # Basis index = fermion bits interpreted in base 2, then bosons in base 3.
    vacuum_donor = np.arange(N)*size + np.ravel_multi_index(BITS.T, (3,)*D)
    idx = np.r_[vacuum_donor, vacuum_donor + N*size]
    outside = np.setdiff1d(np.arange(2*N*size), idx)
    energy = np.r_[COUNT, COUNT+1] * .5  # donor .5 and each member of a pair .25
    terms = []
    pair = []
    for i in range(D):
        op = np.kron(a @ c[i].T, b[i].T)
        check(op[np.ix_(outside, idx)], 0.)
        check(op[np.ix_(idx, outside)], 0.)
        matched = op[np.ix_(idx, idx)]
        check((energy[:, None]-energy)*matched, 0.)
        terms.append(matched)
        pair.append(np.kron(c[i], b[i])[np.ix_(vacuum_donor, vacuum_donor)])

    composite = np.zeros((D, D, N, N))
    ordinary = np.zeros_like(composite)
    for i in range(D):
        for j in range(D):
            check(pair[i] @ pair[j]+pair[j] @ pair[i], 0.)
            check(pair[i] @ pair[j].T+pair[j].T @ pair[i], (i == j)*np.eye(N))
            composite[i, j] = pair[j].T @ pair[i]
            # Multiply before compressing. A single c_i leaves the matched space.
            op = np.kron(c[j].T @ c[i], np.eye(size))
            ordinary[i, j] = op[np.ix_(vacuum_donor, vacuum_donor)]
            check(ordinary[i, j], np.diag(BITS[:, i]) if i == j else 0.)
    return terms, composite, ordinary


def pulse(g, terms):
    forward = sum(z*op for z, op in zip(g, terms))
    values, vectors = np.linalg.eigh(forward + forward.conj().T)
    unitary = (vectors*np.exp(-1j*values)) @ vectors.conj().T
    check(unitary.conj().T @ unitary, np.eye(2*N))
    return unitary


def count_law(C):
    p = np.ones(1)
    for x in np.linalg.eigvalsh(C):
        p = np.convolve(p, [1-x, x])
    return p


def scenarios():
    rng = np.random.default_rng(17088132)
    direction = np.array([1., 1j, np.exp(.31j)])/np.sqrt(3.)
    orthogonal = np.fft.fft(np.eye(D), norm='ortho')
    yield 'same', np.r_[np.pi/2, 0., rng.uniform(0, 5, 14)][:, None]*direction
    yield 'orthogonal', orthogonal*(np.pi/2)
    yield 'cycle', np.tile(orthogonal, (5, 1))*rng.uniform(0, 4, (15, 1))
    z = rng.normal(size=(40, D)) + 1j*rng.normal(size=(40, D))
    yield 'changing', z/np.linalg.norm(z, axis=1)[:, None]*rng.uniform(0, 6, (40, 1))


def run(name, pulses, f, operators):
    terms, composite, ordinary = operators
    rho = np.zeros((N, N), complex)
    rho[0, 0] = 1.
    B = np.eye(D)
    errors = np.zeros(4)
    for j, g in enumerate(pulses):
        gate = pulse(g, terms)
        state = gate @ np.kron(np.diag([1-f, f]), rho) @ gate.conj().T
        rho = state.reshape(2, N, 2, N).trace(axis1=0, axis2=2)
        check(rho.trace(), 1.)
        check(rho, rho.conj().T)
        check(np.min(np.linalg.eigvalsh(rho)).clip(max=0), 0.)
        check(rho[COUNT[:, None] != COUNT], 0.)

        # Independent single-particle prediction, ordered from right to left.
        length = np.linalg.norm(g)
        if length:
            u = g/length
            B = (np.eye(D) - (1-np.cos(length))*np.outer(u, u.conj())) @ B
        C = f*(np.eye(D) - B @ B.conj().T)
        measured = np.einsum('ijab,ba->ij', composite, rho)
        bare = np.einsum('ijab,ba->ij', ordinary, rho)
        p = np.bincount(COUNT, weights=rho.diagonal().real)
        errors[0] = max(errors[0], check(measured, C))
        errors[1] = max(errors[1], check(bare, np.diag(C.diagonal())))
        errors[2] = max(errors[2], check(p, count_law(C)))
        for subset in BITS:
            include = np.all(BITS >= subset, axis=1)
            take = subset == 1
            moment = rho.diagonal()[include].sum()
            errors[3] = max(errors[3], check(moment, np.linalg.det(C[np.ix_(take, take)])))

        if name == 'same':
            check(p, np.array([1-f, f, 0., 0.]))
            if j == 0 and f == .5:
                # Treating ordinary fermion occupations as independent fails.
                check(abs(measured[0, 1]), 1/6)
                check(count_law(bare)[2:].sum(), 2/27)
        if name == 'orthogonal':
            check(np.trace(C), f*(j+1))
            if j+1 == D:
                check(C, f*np.eye(D))
    return errors


def main():
    operators = matrices()
    cases = 0
    peak = np.zeros(4)
    for name, pulses in scenarios():
        for f in (0., .125, .5, 1.):
            peak = np.maximum(peak, run(name, pulses, f, operators))
            cases += len(pulses)
    print('pulse readouts', cases)
    print('largest errors for composite, ordinary, count, joint moments',
          *(f'{x:.3g}' for x in peak))


if __name__ == '__main__':
    main()
