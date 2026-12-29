"""Independent small dense Hamiltonian and spectral distance checks."""
from pathlib import Path
import sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mixing import compare
from state import System


def dense(rng):
    # Direct Kronecker sums in the radial number basis, before quadrature.
    n, L, g, dims = 13, 5., 2.3, (3, 4)
    m = np.prod(dims)
    x = np.arange(1, n+1)
    y = (2*x/(n+1)-1)*L
    sine = np.sin(np.pi*np.outer(x, x)/(n+1))*np.sqrt(2/(n+1))
    pump = sine @ np.diag((np.pi*x/(2*L))**2/2) @ sine.T + np.diag((y*y-1)/2)
    K = np.kron(pump, np.eye(m))
    H = K.copy()
    free = np.zeros_like(H)
    for level, size in enumerate(dims, 1):
        d = level**2
        k = np.arange(size)
        f = np.sqrt(d+.21*g*g)
        off = np.sqrt((k[:-1]+1)*(k[:-1]+d/2))/f
        q2 = np.diag((2*k+d/2)/f)+np.diag(off, 1)+np.diag(off, -1)
        p2 = 2*np.diag((2*k+d/2)*f)-q2*f*f
        def lift(a):
            return np.kron(a, np.eye(dims[1])) if level == 1 else np.kron(np.eye(dims[0]), a)
        w2 = d+g*g*y*y
        H += (np.kron(np.eye(n), lift(p2))+np.kron(np.diag(w2), lift(q2))
              -d*np.kron(np.diag(np.sqrt(w2)), np.eye(m)))/2
        free += np.kron(np.eye(n), lift(p2+d*q2-level**3*np.eye(size)))/2

    model = System(g, n, L, dims).ground()
    B = np.kron(np.eye(n), np.kron(model.rad[0][1], model.rad[1][1]))
    u = rng.normal(size=n*m)+1j*rng.normal(size=n*m)
    u /= np.linalg.norm(u)
    wave = (B.T @ u).reshape(model.shape)
    obs = model.observe(wave)
    action = np.linalg.norm(B @ model.H0(wave).ravel()-H @ u)
    moments = max(abs(obs[key]-np.vdot(u, a @ u))
                  for key, a in [('K', K), ('free', free), ('chi', H-K)])
    ground = abs(np.linalg.eigvalsh(H)[0]-model.G)
    assert max(action, moments, ground) < 1.e-10
    print('Dense 156 by 156 errors in action, moments, ground', action, moments, ground)

    # Compare unforced propagation of the numerical ground to a matrix exponential.
    t = .1
    target = expm(-1j*t*H) @ B @ model.u.ravel()
    errors = []
    for steps in (4, 8, 16, 32):
        a, _ = model.advance(t, np.zeros_like, np.zeros_like, steps)
        errors.append(float(np.linalg.norm(target-B @ a.ravel())))
    assert all(a > b for a, b in zip(errors, errors[1:]))
    assert 14 < errors[-2]/errors[-1] < 18 and errors[-1] < 1.e-8
    print('Split errors at 4, 8, 16, 32 steps', errors)


def distances(rng):
    # Independently minimize sum(t)/2 over sorted y majorized by p, |y-q| <= t.
    worst = 0.
    for n in range(2, 8):
        I = np.eye(n)
        Z = np.zeros_like(I)
        A = np.block([[np.tril(np.ones_like(I)), Z], [I, -I], [-I, -I],
                      [I[1:]-I[:-1], Z[1:]]])
        for _ in range(5):
            p, q = (np.sort(x)[::-1] for x in rng.dirichlet(np.ones(n), 2))
            rhs = np.r_[np.cumsum(p), q, -q, np.zeros(n-1)]
            sol = linprog(np.r_[np.zeros(n), np.ones(n)/2], A, rhs,
                          [np.r_[np.ones(n), np.zeros(n)]], [1.], method='highs')
            assert sol.success
            worst = max(worst, abs(compare(p, q)['gap']-sol.fun))
    assert worst < 1.e-10
    print('Largest distance discrepancy across 30 linear programs', worst)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    rng = np.random.default_rng(25)
    dense(rng)
    distances(rng)
