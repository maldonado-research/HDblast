"""Two single-donor slabs sharing a finite dissipative chain. See absorb_pair.md."""
import os

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.integrate import romb
from scipy.linalg import block_diag, eigh_tridiagonal, expm, norm, solve, sqrtm

K = E = 5.
L = 9.7
DELTA = .125
Q = np.array([0, 1, 1, 2])
SWAP = np.array([0, 2, 1, 3])
GAPS = (0., .25, .5, 1., 5.)
PROFILES = ((240, 'smooth'), (288, 'quartic'), (352, 'smooth'))
START = 24
SCALE = 2*np.sqrt(K*E)


def velocity(b):
    """Outgoing root rotated away from the open and closed spectral axes."""
    return np.exp(1j*np.pi/4)*sqrtm(-1j*(np.eye(len(b))-b/E))


def ramp(n, profile):
    x = np.maximum(0., np.arange(n)-START)/(n-1-START)
    if profile == 'quartic':
        return .32*x**4
    if profile == 'smooth':
        return 2*(x*(1-np.exp(-10*x))/(20-19*x))**2
    if profile == 'none':
        return 0.*x
    raise ValueError(profile)


def slab(n, profile):
    """Full reflection and transmission matrices in local (passive, active) order."""
    vals, bath = eigh_tridiagonal(np.r_[0., np.full(n-1, 8.)], np.ones(n-1))
    vals -= vals[0]
    w = ramp(n, profile)
    h = np.diag(vals+0j)
    h[1:, 1:] -= 1j*bath[:, 1:].T @ (w[:, None]*bath[:, 1:])
    eye = np.eye(n)
    free = [h-DELTA*j*eye for j in range(3)]
    v = np.array([velocity(f) for f in free])
    assert max(abs(v[:, 0, 0]-np.sqrt(1+DELTA*np.arange(3)/E))) < 1e-12
    flip = 2*np.outer(bath[0], bath[0])-eye
    r, t, interiors = [], [], []
    defects = []
    for passive in (0, 1):
        b = np.block([[free[passive], flip], [flip, free[passive+1]]])
        u = velocity(b)
        phase = expm(1j*SCALE*L*u)
        ext = block_diag(*v[passive:passive+2])
        a = ext+u
        c = (ext-u) @ phase
        # Symmetric and antisymmetric inputs at the two faces.
        plus = solve(a+c, 2*ext, assume_a='gen')
        minus = solve(a-c, 2*ext, assume_a='gen')
        f, g = (plus+minus)/2, (plus-minus)/2
        interiors.append((u, f, g))
        r.append(f + phase @ g - np.eye(2*n))
        t.append(phase @ f + g)
        defects.extend((norm(ext @ (np.eye(2*n)-r[-1]) - u @ (f-phase @ g)),
                        norm(ext @ t[-1] - u @ (phase @ f-g))))
    return v, block_diag(*r), block_diag(*t), max(defects), (bath, w, interiors)


def sink(bath, w, u, length, steps, forward, backward=None):
    """Integrate twice the projected absorber density for each incident column."""
    n, count = len(w), forward.shape[1]
    step = expm(1j*SCALE*length/steps*u)
    initial = forward if backward is None else np.hstack((forward, backward))
    history = np.empty((steps+1, *initial.shape), complex)
    history[0] = initial
    for j in range(steps):
        history[j+1] = step @ history[j]
    field = history[:, :, :count]
    if backward is not None:
        field = field + history[::-1, :, count:]
    projected = (np.sqrt(2*w)[:, None]*bath[:, 1:]).astype(complex)
    values = np.zeros((steps+1, count))
    for k in range(0, len(u), n):
        data = field[:, k+1:k+n, :].swapaxes(0, 1).reshape(n-1, -1)
        excited = projected @ data
        values += np.sum(abs(excited)**2, axis=0).reshape(steps+1, count)
    return romb(values, dx=length/steps, axis=0)


def pair(n, profile, gaps=GAPS, steps=256):
    """Return rows (d, R, T, deficit, integrated sink) and matching error."""
    v, r, t, err, (bath, w, interiors) = slab(n, profile)
    speeds = np.sqrt(1.+DELTA*Q/E)
    rows, incoming, outer, middle = [], [], [], []
    for d in gaps:
        phase = np.array([expm(1j*SCALE*d*vk) for vk in v])

        def gap(a):
            # Propagate all channels, then exchange local donor labels.
            y = phase[Q] @ a.reshape(4, n, -1)
            return y[SWAP].reshape(a.shape)

        # Incidences y from the left at slab B, x from the right at slab A.
        c = gap(r)
        b = gap(t[:, 0])
        plus = solve(np.eye(4*n)-c, b, assume_a='gen')
        minus = solve(np.eye(4*n)+c, b, assume_a='gen')
        y, x = (plus+minus)/2, (plus-minus)/2
        err = max(err, norm(y-gap(t[:, 0]+r @ x)), norm(x-gap(r @ y)))
        refl = r[:, 0]+t @ x
        trans = t @ y
        incoming.append((x, y))
        outer.append((refl, trans))
        middle.append((t[:, 0]+r @ x, (r @ y).reshape(4, n)[SWAP].ravel()))
        R = abs(refl[::n])**2 @ speeds
        T = abs(trans[::n])**2 @ speeds
        rows.append((d, R, T, 1-R-T))
    loss = np.zeros(len(gaps))
    if profile != 'none':
        # Columns for slab A followed by those for B, each in its local basis.
        x, y = np.array(incoming).transpose(1, 2, 0)
        incident = np.zeros_like(y)
        incident[0] = 1
        left = np.hstack((incident, y))
        right = np.hstack((x, np.zeros_like(y)))
        for passive, (u, f, g) in enumerate(interiors):
            sl = slice(2*n*passive, 2*n*(passive+1))
            fw = f @ left[sl]+g @ right[sl]
            bw = g @ left[sl]+f @ right[sl]
            interior = sink(bath, w, u, L, steps, fw, bw)
            loss += interior.reshape(2, -1).sum(axis=0)
        for i, (d, amplitudes) in enumerate(zip(gaps, middle)):
            if d > 0:
                fw, bw = np.reshape(amplitudes, (2, 4, n))
                for j, uj in enumerate(v):
                    loss[i] += sink(bath, w, uj, d, steps//2, fw[Q == j].T, bw[Q == j].T).sum()
        # The incoming ground wave has zero projection onto the absorber.
        rays = np.array(outer).reshape(len(gaps), 2, 4, n)
        for j, uj in enumerate(v):
            exterior = rays[:, :, Q == j, :].reshape(-1, n).T
            tail = sink(bath, w, uj, 10., steps, exterior)
            loss += tail.reshape(len(gaps), -1).sum(axis=1)
    return np.column_stack((rows, loss)), err


def main():
    """Return direct sink estimates from the longest chain, indexed by gap."""
    control, err = pair(96, 'none')
    assert err < 1e-11 and max(abs(control[:, 3])) < 1e-11
    print('Without absorption, maximum deficit magnitude %.3g' % max(abs(control[:, 3])))
    print('n profile gap R T deficit sink')
    results = []
    mismatch = imbalance = 0.
    for n, profile in PROFILES:
        rows, err = pair(n, profile)
        assert np.isfinite(rows).all() and np.min(rows[:, 1:]) > 0
        mismatch = max(mismatch, err)
        imbalance = max(imbalance, max(abs(rows[:, 3]-rows[:, 4])))
        for d, r, t, deficit, integrated in rows:
            print(n, profile, d, f'{r:.12e} {t:.12e} {deficit:.12e} {integrated:.12e}')
        results.append(rows[:, -1])
    drift = max(np.ptp(results, axis=0))
    print('Max matching error %.3g, imbalance %.3g, sink spread %.3g' %
          (mismatch, imbalance, drift))
    assert mismatch < 1e-11 and imbalance < 1e-11 and drift < 5e-11
    return dict(zip(GAPS, results[-1]))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
