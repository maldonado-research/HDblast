"""Real-space absorber check for independent chains at incident energy 5."""
import os
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.linalg import block_diag, eig, eigh, solve
from scipy.sparse.linalg import gmres, LinearOperator
from scipy.special import roots_legendre

L = 9.7
E = 5.
DELTA = .125
GAPS = (0., .15, 1.)
LEVELS = Path(__file__).with_name('levels.csv')


def termination(rate, gap):
    """Match all six target energies, open and closed, at this gap."""
    data = np.loadtxt(LEVELS, delimiter=',', skiprows=1)
    row = data[data[:, 0] == gap, 1:][0]
    z = E-row-2
    closed = z[z < -2]
    z = z[z > -2]
    assert len(closed) <= 1 and len(z)+len(closed) == 6
    base = -1
    eps = .03
    y = z
    if closed.size:
        pole = closed[0]
        base = pole/2+np.sqrt((pole/2)**2-1)
        y = z-eps**2/(z-pole)
    dist = abs(y[:, None]-y)+np.eye(len(y))
    width = rate*dist.min(axis=1)
    d = np.r_[y-width, y+width]
    w = np.r_[width, width]
    tail = 1/(y[:, None]-d+1j*w)
    rhs = z/2-1j*np.sqrt(1-(z/2)**2)-1/(z-base)
    coeff = solve(np.vstack((tail.real, tail.imag)), np.r_[rhs.real, rhs.imag])
    assert max(abs(tail@coeff-rhs)) < 1e-13 and min(coeff) > 0
    leaves = np.diag(np.r_[base, d])
    edges = np.sqrt(np.r_[1, coeff])
    loss = np.r_[0, w]
    if closed.size:
        stubs = eps*np.eye(len(w))
        below = np.column_stack((np.zeros(len(w)), stubs))
        leaves = np.block([[leaves, below.T], [below, pole*np.eye(len(w))]])
        edges = np.r_[edges, np.zeros(len(w))]
        loss = np.r_[loss, np.zeros(len(w))]
    # Check the assembled finite termination, including the lossless pole.
    for target in E-row-2:
        mat = target*np.eye(len(loss))-leaves+1j*np.diag(loss)
        value = edges@solve(mat, edges, assume_a='gen')
        exact = target/2-1j*np.sqrt(1-(target/2)**2+0j)
        assert abs(value-exact) < 1e-11
    return leaves, loss, edges


def modes(matrix):
    """Transpose normalization for a complex symmetric matrix."""
    values, u = eig(matrix)
    u /= np.sqrt(np.einsum('ij,ij->j', u, u))[None, :]
    err = np.max(abs(u.T@u-np.eye(len(u))))
    return values, u, err


def bath(n, rate, gap):
    """Real-space chains. Use None for a finite reflecting chain."""
    h = np.diag(np.r_[0., np.full(n-1, 8.)])
    w = np.zeros(n)
    count = n
    if rate == 'smooth':
        x = np.maximum(0., np.arange(n)-16)/(n-17)
        w = 2*(x*(1-np.exp(-10*x))/(20-19*x))**2
    elif rate is not None:
        d, loss, bonds = termination(rate, gap)
        count = n-len(d)
        h[count:, count:] += d
        w[count:] = loss
        h[count-1, count:] = bonds
        h[count:, count-1] = bonds
    for i in range(count-1):
        h[i, i+1] = h[i+1, i] = 1
    vals, b = eigh(h, driver='evd')
    assert abs(vals[0]+1/8) < 1e-12
    vals -= vals[0]
    # Exact projection of both incident and escaping ground channels off the sink.
    excited = np.diag(vals[1:])-1j*b[:, 1:].T@(w[:, None]*b[:, 1:])
    z, u, err = modes(excited)
    basis = np.column_stack((b[:, 0], b[:, 1:]@u))
    levels = np.r_[0, z]
    assert np.min(z.real) > E+2*DELTA
    return levels, basis, w, err


def root(h):
    """Rotated outgoing wave number, giving the positive real or decaying root."""
    return np.exp(1j*np.pi/4)*np.sqrt(-20j*(E-h))


def slab(n, rate, gap):
    """Reflection/transmission of one slab, as blocks for each spectator mode."""
    a, basis, w, err = bath(n, rate, gap)
    h = np.r_[a, a-DELTA]
    flip = 2*np.outer(basis[0], basis[0])-np.eye(n)
    active = np.diag(h)+np.kron([[0, 1], [1, 0]], flip)
    energy, u, err1 = modes(active)
    q = root(h[:, None]+h)
    k = root(h[:, None]+energy)
    m = 2*n
    r = np.empty((m, m, m), complex)
    t = np.empty_like(r)
    eye = np.eye(m)
    for j, v in enumerate(q):
        p = np.exp(1j*L*k[j])
        left = (v[:, None]+k[j])*u
        right = (v[:, None]-k[j])*u*p
        plus = solve(left+right, eye*(2*v), assume_a='gen')
        minus = solve(left-right, eye*(2*v), assume_a='gen')
        face1 = u@((1+p)[:, None]*plus)
        face2 = u@((1-p)[:, None]*minus)
        r[j] = .5*(face1+face2)-eye
        t[j] = .5*(face1-face2)
    return q, r, t, max(err, err1), (basis, w, k, u)


def field(k, u, q, a, b, out1, out2):
    """Reconstruct internal amplitudes from the two boundary values."""
    phase = np.exp(1j*L*k)
    left_field = (a+out1)@u
    r = (b+out2)@u
    f = (left_field-phase*r)/(1-phase**2)
    g = (r-phase*left_field)/(1-phase**2)
    err = max(np.max(abs(q*(a-out1)-(k*(f-phase*g))@u.T)),
              np.max(abs(q*(b-out2)-(k*(g-phase*f))@u.T)))
    return f, g, err


def sink(basis, w, k, length, order, fw, bw=None, u=None):
    """Spatially integrated sink for the active and passive chains, respectively."""
    x, weights = roots_legendre(order)
    x = length*(x+1)/2
    weights *= length/2
    # Physical site basis and projected loss rows in each local basis.
    damp = np.sqrt(2*w[w > 0])[:, None]*basis[w > 0]
    damp[:, 0] = 0
    amp = block_diag(basis, basis)
    loss = block_diag(damp, damp)
    a = amp if u is None else amp@u
    damping_rows = loss if u is None else loss@u
    out = np.zeros(2)
    for j in range(0, len(x), 12):
        sl = slice(j, j+12)
        p = x[sl, None, None]
        data = fw*np.exp(1j*p*k)
        if bw is not None:
            data += bw*np.exp(1j*(length-p)*k)
        for i, z in enumerate((amp@(data@damping_rows.T), (loss@data)@a.T)):
            out[i] += weights[sl]@np.sum(abs(z)**2, axis=(1, 2))
    return out


def run(n, rate, order=128, gaps=GAPS):
    """Returns rows (gap, R, T, deficit, sink A, sink B), maximum check errors."""
    m = 2*n

    def reflect(x):
        return np.einsum('ijk,ik->ij', r, x)

    def transmit(x):
        return np.einsum('ijk,ik->ij', t, x)

    e = np.zeros((m, m), complex)
    e[0, 0] = 1
    results, defect, orth = [], 0., 0.
    for d in gaps:
        q, r, t, err, (basis, w, k, u) = slab(n, rate, d)
        orth = max(orth, err)
        c = transmit(e)
        phase = np.exp(1j*d*q)

        def gap(x):
            return (phase*x).T

        def match(sign):
            def fun(x):
                return x+sign*gap(reflect(x.reshape(m, m))).ravel()
            op = LinearOperator((m*m, m*m), matvec=fun, dtype=np.complex128)
            z, info = gmres(op, gap(c).ravel(), rtol=5e-14, restart=180, maxiter=8)
            assert info == 0
            return z.reshape(m, m)

        plus, minus = match(-1), match(1)
        y, x = .5*(plus+minus), .5*(plus-minus)
        refl = reflect(e)+transmit(x)
        tran = transmit(y)
        fw = c+reflect(x)
        bw = reflect(y)
        speeds = q[::n, ::n].real/10
        R = np.sum(abs(refl[::n, ::n])**2*speeds)
        T = np.sum(abs(tran[::n, ::n])**2*speeds)
        f1, g1, err1 = field(k, u, q, e, x, refl, fw)
        f2, g2, err2 = field(k, u, q, y, np.zeros_like(y), bw, tran)
        defect = max(defect, err1, err2, np.max(abs(y-gap(fw))), np.max(abs(x-gap(bw))))
        loss = np.zeros(2)
        if rate is not None:
            loss += sink(basis, w, k, L, order, f1, g1, u)
            loss += sink(basis, w, k, L, order, f2, g2, u)[::-1]
            if d > 0:
                loss += sink(basis, w, q, d, order//2, fw, bw.T)
            loss += sink(basis, w, q, 10, order//2, refl)
            loss += sink(basis, w, q, 10, order//2, tran)[::-1]
        results.append((d, R, T, 1-R-T, loss[0], loss[1]))
    return np.array(results), orth, defect


def main():
    """Return per-chain integrated loss probabilities on the final grid."""
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    control, orth, defect = run(44, None)
    print('Reflecting control, largest deficit magnitude %.3g' % max(abs(control[:, 3])))
    assert max(abs(control[:, 3])) < 1e-11
    smooth, _, _ = run(80, 'smooth', gaps=(0., 1.))
    print('Unmatched smooth ramp, losses at 0 and 1', smooth[:, 4:].sum(axis=1))
    assert np.max(abs(smooth[:, 3]-smooth[:, 4:].sum(axis=1))) < 2e-12
    print('n rate gap R T deficit sink_A sink_B')
    results, imbalance = [], 0.
    for n, rate, order in ((64, .01, 112), (80, .025, 128), (96, .015, 144)):
        rows, err, residual = run(n, rate, order)
        defect = max(defect, residual)
        orth = max(orth, err)
        assert np.isfinite(rows).all() and np.min(rows[:, 1:]) > 0
        imbalance = max(imbalance, np.max(abs(rows[:, 3]-rows[:, 4:].sum(axis=1))))
        for d, *row in rows:
            print(n, rate, d, ' '.join(f'{v:.13e}' for v in row))
        results.append(rows[:, 4:])
    drift = np.max(np.ptp(results, axis=0))
    final = results[-1]
    print('Max transpose defect %.3g, matching residual %.3g' % (orth, defect))
    print('Max imbalance %.3g, single-chain spread %.3g' % (imbalance, drift))
    assert orth < 1e-7 and defect < 1e-9 and imbalance < 2e-12 and drift < 2e-12
    return dict(zip(GAPS, final))


if __name__ == '__main__':
    main()
