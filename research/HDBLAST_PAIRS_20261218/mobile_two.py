"""Two mobile donors. Independent finite-site and Gauss-Radau scattering test."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

from time import perf_counter
import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal, solve
from scipy.sparse.linalg import LinearOperator, gmres

M, L, D = 20., 9.7, 1/8
E, J = 5., .08
GAPS = (0., .25, 1., 5.)


def matrices(sites, nodes):
    """Diagonalize finite Jacobi matrices including separate local ground vectors."""
    h = np.full(sites, 65/8)
    h[0], h[-1] = 1/8, 8.
    energy, rotation = eigh_tridiagonal(h, np.ones(sites-1))
    assert abs(energy[0]) < 1e-12 and min(energy[1:]) > 49/8
    energy[0] = 0.
    # n-site Jacobi truncation with linear zero-energy solution v_j=j+1.
    # The last diagonal pins the lower endpoint in a Radau rule.
    diag = np.full(nodes, 2*J)
    diag[-1] = J*(nodes-1)/nodes
    eps, modes = eigh_tridiagonal(diag, np.full(nodes-1, -J))
    assert abs(eps[0]) < 1e-12 and eps[-1] < 4*J
    eps[0] = 0.
    weights = modes[0]**2
    assert abs(weights.sum()-1) < 1e-13
    assert abs(weights@eps-2*J) < 1e-13
    assert abs(weights@((eps-2*J)**2)-J**2) < 1e-13
    flip = np.zeros((nodes+1, nodes+1))
    flip[0, 1:] = flip[1:, 0] = modes[0]
    reversal = 2*np.outer(rotation[0], rotation[0])-np.eye(sites)
    f = (np.r_[0., eps-D][:, None]+energy).ravel()
    g, U = eigh(np.diag(f)+np.kron(flip, reversal), driver='evd')
    return f, g, U


def slab(sites, nodes, energy=E):
    """Build a left-incident response from two directional waves, without parity."""
    f, g, U = matrices(sites, nodes)
    N = len(f)
    ground = np.arange(0, N, sites)
    k = np.sqrt(M*(energy-f[:, None]-f)+0j)
    q = np.sqrt(M*(energy-f[:, None]-g)+0j)
    assert np.count_nonzero(k.real) == len(ground)**2
    r = np.empty((N, N, N), complex)
    t = np.empty((len(ground), len(ground), N), complex)
    incident_t = np.zeros_like(k)
    I = np.eye(N)
    defect = 0.
    for j in range(N):
        p = np.exp(1j*q[j]*L)
        a = (k[j, :, None]+q[j])*U
        b = (k[j, :, None]-q[j])*U*p
        # a fwd + b back = 2 k,  b fwd + a back = 0
        inverse_b = solve(a, b, assume_a='gen', check_finite=False)
        fwd = solve(a-b@inverse_b, I*(2*k[j]), assume_a='gen', check_finite=False)
        back = -inverse_b@fwd
        r[j] = U@(fwd+p[:, None]*back)-I
        if j % sites == 0:
            right = U@(p[:, None]*fwd+back)
            if j == 0:
                incident_t[0] = right[:, 0]
            t[j//sites] = right[ground]
            # Flux test on all open input columns for this spectator.
            v = k[j, ground].real
            rr = r[j][np.ix_(ground, ground)]
            tt = right[np.ix_(ground, ground)]
            check = rr.conj().T@(v[:, None]*rr)+tt.conj().T@(v[:, None]*tt)
            defect = max(defect, np.max(abs(check-np.diag(v))))
    return k, r, t, ground, incident_t, defect


def act(blocks, signal):
    return (blocks@signal[..., None])[..., 0]


def both(model, gap):
    """All arrays use row B and column A, even at the second region."""
    k, r, t, ground, entering, single_error = model
    phase = np.exp(1j*k*gap)
    rhs = np.stack((np.zeros_like(k), phase*entering))
    shape = rhs.shape

    def residual(x):
        a, b = x.reshape(shape)
        return np.stack((a-phase*act(r, b.T).T, b-phase*act(r, a))).ravel()

    history = []
    system = LinearOperator((rhs.size, rhs.size), matvec=residual, dtype=complex)
    z, info = gmres(system, rhs.ravel(), rtol=2e-14, restart=44, maxiter=6,
                    callback=history.append, callback_type='pr_norm')
    assert info == 0
    err = np.max(abs(residual(z)-rhs.ravel()))
    agap, bgap = z.reshape(shape)
    left = act(t, agap[ground])
    left[0] += r[0, ground, 0]
    right = act(t, bgap.T[ground]).T
    v = k[np.ix_(ground, ground)].real/k[0, 0].real

    def flux(ray):
        p = v*abs(ray)**2
        return [p[0, 0], p[0, 1:].sum(), p[1:, 0].sum(), p[1:, 1:].sum()]

    currents = np.array(flux(left)+flux(right))
    return currents, len(history), err, single_error


def run(sites, nodes, energy=E):
    start = perf_counter()
    model = slab(sites, nodes, energy)
    worst = np.zeros(3)
    rows = {}
    for d in GAPS:
        currents, count, residual, local = both(model, d)
        rows[d] = currents
        err = abs(sum(currents)-1.)
        print(sites, nodes, d, count, err, *currents, flush=True)
        worst = np.maximum(worst, (local, residual, err))
        assert np.isfinite(currents).all() and np.min(currents) > 0
        assert max(worst) < 1e-10
    print('Max local flux, gap residual, full flux', *worst, flush=True)
    print('Seconds', perf_counter()-start, flush=True)
    return rows


def packet(sites=16, nodes=14):
    """Boole quadrature over a uniform packet and a lower-order Simpson check."""
    grid = [run(sites, nodes, E+x*.0005) for x in range(-2, 3)]
    out = {}
    for d in GAPS:
        a = np.array([row[d] for row in grid])
        out[d] = np.array([7., 32., 12., 32., 7.])@a/90
        lower = np.array([1., 4., 1.])@a[::2]/6
        print('Packet', d, np.max(abs(out[d]-lower)), *out[d], flush=True)
        assert abs(out[d].sum()-1.) < 1e-10
    return out


def ratios(currents):
    """Joint conversion probability over product of marginals in each sample."""
    def ratio(p):
        return p[3]*p.sum()/((p[1]+p[3])*(p[2]+p[3]))
    a, b = np.split(currents, 2)
    return ratio(a+b), ratio(a), ratio(b)


def main():
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    print("sites nodes gap steps imbalance R00 RA RB RAB T00 TA TB TAB")
    cases = [run(s, n) for s, n in ((8, 6), (12, 10), (16, 14), (20, 16))]
    print("Joint/marginal-product ratios by gap for all, reflected, transmitted")
    for d in GAPS:
        print(d, *ratios(cases[-1][d]))
    shifts = [max(np.max(abs(cases[-1][d]-row[d])) for d in GAPS) for row in cases[:-1]]
    print("Largest absolute changes against final grid", *shifts)
    assert shifts[-1] < 1.e-9
    return cases[-1]


if __name__ == '__main__':
    main()
