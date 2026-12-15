"""Independent CAR and KMS checks for the thermal construction in fock.md.

Run python3 -I -B cold_check.py with NumPy and SciPy. No external data.
"""
import numpy as np
from scipy.special import expit


def adj(m):
    return m.conj().T


def close(a, b):
    np.testing.assert_allclose(a, b, atol=2e-12, rtol=0)


def annihilators(n):
    c = np.zeros((n, 2**n, 2**n), complex)
    for i in range(n):
        for b in range(2**n):
            if b & (1 << i):
                sign = (-1)**((b % (1 << i)).bit_count())
                c[i, b ^ (1 << i), b] = sign
    return c


def check(h, vectors, temp):
    n = len(h)
    c = annihilators(n)
    eye = np.eye(2**n)
    # Observable with expectation F_ij = <c_j^dagger c_i>.
    obs = np.array([[adj(cj) @ ci for cj in c] for ci in c])

    def lift(m):
        return np.einsum('ji,ijab->ab', m, obs)

    def split(levels):
        diff = levels[None, :] - levels[:, None]
        if temp:
            return expit(diff/(2*temp))
        return (1+np.sign(diff))/2

    # Full Fock construction. Solve W sqrt(rho) = sqrt(rho) W^dagger
    # and W+W^dagger = G entrywise, independently of the proposed L.
    energies = np.diag(lift(np.diag(h))).real
    f = expit(-h/temp) if temp else np.zeros_like(h)
    jumps = []
    for v in vectors:
        loss = np.einsum('i,iab->ab', v.conj()*np.sqrt(1-f), c)
        gain = adj(np.einsum('i,iab->ab', v.conj()*np.sqrt(f), c))
        jumps.extend([loss, gain])
    g = sum(adj(j) @ j for j in jumps)
    w = g*split(energies)
    close(w+adj(w), g)
    # Column vectorization of the bath generator acting on observables.
    bath = sum(np.kron(j.T, adj(j)) for j in jumps)
    bath -= np.kron(eye, adj(w)) + np.kron(w.T, eye)
    root = np.exp(-energies/(2*temp)) if temp else (energies == 0).astype(float)
    root /= np.linalg.norm(root)
    rho = np.diag(root**2)
    close(bath @ eye.flatten('F'), 0)
    close(adj(bath) @ rho.flatten('F'), 0)
    if temp:
        # Normalize the basis in the KMS product to test even rare states.
        weight = np.sqrt(np.kron(root, root))
        normalized = bath * (weight[:, None]/weight[None, :])
        close(normalized, adj(normalized))

    # Compare the one-particle witness on every matrix element of every
    # quadratic observable. Bare free precession is common to both sides.
    gamma = vectors.T @ vectors.conj()
    a = gamma * np.sqrt(np.outer(f, f))
    b = gamma * np.sqrt(np.outer(1-f, 1-f))
    r = a+b
    if temp:
        d = np.sqrt(f*(1-f))
        ell = r * d[:, None]/(d[:, None]+d[None, :])
    else:
        ell = gamma * split(h)
    close(w, g/2 + lift((ell-adj(ell))/2))
    for i, j in np.ndindex(n, n):
        predicted = a[i, j]*eye - sum(
            ell[i, k]*obs[k, j]+ell[j, k].conj()*obs[i, k] for k in range(n))
        close(bath @ obs[i, j].flatten('F'), predicted.flatten('F'))

    q = adj(ell) @ np.diag(h) + np.diag(h) @ ell
    if not temp:
        close(q, gamma*np.minimum.outer(h, h))
        assert np.linalg.eigvalsh(q)[0] > -2e-12
        assert np.linalg.eigvalsh(lift(q))[0] > -2e-12
    return ell, np.linalg.eigvalsh(q)[0]


def main():
    vectors = np.array([[1, -.6+.8j, -1j], [.4+.3j, .2, .6j], [.1j, -.3+.1j, .1]])
    for heights in ([.5, 1., 2.5], [1.25, .5, 1.25]):
        for rank in (1, 3):
            v = vectors[:rank]
            assert np.linalg.matrix_rank(v) == rank
            cases = [check(np.array(heights), v, t) for t in (0., .008, .5, 1., 25.)]
            close(cases[0][0], cases[1][0])
            if rank == 1 and heights[0] == .5:
                assert cases[0][1] > .1 and cases[-1][1] < -.1
                print('Smallest energy-loss eigenvalue at T=0 and 25',
                      f'{cases[0][1]:.8f}', f'{cases[-1][1]:.8f}')
    print('Verified 20 Fock cases, 16 positive-temperature KMS tests and 180 observable identities.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
