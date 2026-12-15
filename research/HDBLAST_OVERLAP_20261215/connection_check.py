"""Small independent Dirac-mode balance check for connection.md.

Propagate a covariance in the fixed chiral basis with an auxiliary mode coupled
to the right component. Check the integrated corrected observable after changing
basis. This is a short-interval matrix test, not a self-consistent FRW solution.
"""
from math import exp, log

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag


N = 3
SIZE = 2*N+1
I = np.eye(N)
Z = np.zeros_like(I)
Y = 2.
MID = log(Y)
MU = .01
KAPPA = np.sqrt(1-4*MU**2)
G = 5.1e-7


def off(X):
    return np.block([[Z, X], [X.conj().T, Z]])


def projector(b, slope):
    v = b/np.linalg.norm(b)
    dv = v*(slope - np.vdot(v, v*slope).real)
    vv = np.outer(v, v.conj())
    dvv = np.outer(dv, v.conj())
    return I-vv, -dvv-dvv.conj().T


def problem(n, helicity, spread):
    m = MU*(1+spread*np.linspace(-.5, .5, N))
    p = KAPPA*Y*exp(-n)/2
    w = 20*G*exp(-1.5*n)
    # Fixed-basis Hamiltonian, including one coherent auxiliary mode.
    h0 = np.block([[-helicity*p*I, np.diag(m)], [np.diag(m), helicity*p*I]])
    H = block_diag(h0, p*.91).astype(complex)
    phases = np.exp(1j*np.arange(N)*.71)
    H[N:2*N, -1] = .17*phases
    H[-1, N:2*N] = H[N:2*N, -1].conj()

    h = np.hypot(p, m)
    v = p/h
    angle = .5*np.arctan2(m, -helicity*p)
    s, c = np.sin(angle), np.cos(angle)
    S, C = np.diag(s), np.diag(c)
    U = np.block([[C, -S], [S, C]])
    Q, Qp = projector(s*phases, (v*v-helicity*v)/2)
    R, Rp = projector(c*phases, (v*v+helicity*v)/2)
    D, Dp = block_diag(Q, -R), block_diag(Qp, -Rp)
    gamma = -helicity*p*m/(2*h*h)
    B = np.diag(w*gamma/h)
    Bp = B*(3*v*v-2.5)
    K = off(1j*Q@B@R)
    Kp = off(1j*(Qp@B@R+Q@Bp@R+Q@B@Rp))
    V = off(1j*np.diag(gamma))
    diag = np.diag(np.r_[h, -h])/w
    baseline = Dp+1j*(diag@D-D@diag)
    # Evaluate the reduced off-diagonal residual directly.
    g, hmat = np.diag(gamma), np.diag(h)
    gh = np.diag(gamma/h)
    X = (Q@g@(I-R)+(I-Q)@g@R
         -(hmat@Q-Q@hmat)@gh@R-Q@gh@(R@hmat-hmat@R))
    remainder = off(X)+Kp+1j*(V@K-K@V)
    return H/w, U, D, K, baseline, remainder


def trace(A, F):
    return .5*np.trace(A@F).real


def segment(n0, n1, F0, helicity, spread):
    def rhs(n, y):
        H, U, _, _, main, rem = problem(n, helicity, spread)
        F = y[:-2].reshape(SIZE, SIZE)
        rotated = U.T@F[:-1, :-1]@U
        return np.r_[(-1j*(H@F-F@H)).ravel(), trace(main, rotated), trace(rem, rotated)]

    def values(n, F):
        _, U, D, K, _, _ = problem(n, helicity, spread)
        return np.array([trace(U@A@U.T, F[:-1, :-1]) for A in (D, K)])

    sol = solve_ivp(rhs, (n0, n1), np.r_[F0.ravel(), 0., 0.], method="DOP853",
                    rtol=1e-11, atol=1e-13)
    assert sol.success
    result = sol.y[:, -1]
    F = result[:-2].reshape(SIZE, SIZE)
    eig = np.linalg.eigvalsh(F)
    assert 0 < eig[0] < eig[-1] < 1
    delta = values(n1, F)-values(n0, F0)
    residual = abs(delta.sum()-result[-2:].real.sum())
    return F, residual, abs(delta[0]-result[-2].real)


def jump(F, helicity, spread):
    # Erase pairing at the crossing, then test the signed occupation map.
    _, U, D, _, _, _ = problem(MID, helicity, spread)
    W = block_diag(U, 1.)
    pre = W.T@F@W
    s = .83
    post = np.zeros_like(pre)
    post[-1, -1] = pre[-1, -1]
    for j in (0, N):
        idx = slice(j, j+N)
        post[idx, idx] = (1-2*s)*pre[idx, idx]+s*I
    dark = .5*(N-1)+trace(D, post[:-1, :-1])
    total = trace(block_diag(I, -I), (post-pre)[:-1, :-1])
    assert dark >= (N-1)/N*total
    return W@post@W.T


def main():
    rng = np.random.default_rng(37)
    A = rng.standard_normal((SIZE, SIZE))+1j*rng.standard_normal((SIZE, SIZE))
    Q, _ = np.linalg.qr(A)
    F0 = (Q*np.linspace(.05, .95, SIZE))@Q.conj().T
    for helicity in (-1, 1):
        for spread in (0., .1):
            F, e1, u1 = segment(MID-.00012, MID, F0, helicity, spread)
            F = jump(F, helicity, spread)
            _, e2, u2 = segment(MID, MID+.00012, F, helicity, spread)
            print(helicity, spread, "balance", max(e1, e2), "net correction", max(u1, u2))
            assert max(e1, e2) < 2e-12
            assert max(u1, u2) > 1e-10


if __name__ == "__main__":
    main()
