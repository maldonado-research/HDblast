"""Two cubic donors. Real-space Lanczos and direct two-face matching.

The Hamiltonian and current conventions follow Ricardo Maldonado's HDblast
mobile_two example. This script uses a cubic lattice and slab boundary maps.
Run with python3 -I -B cubic_verify.py > replay.csv for currents.
Use --energy for kinetic moments.
"""
import csv
from math import comb
import os
import sys
from time import perf_counter

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.linalg import eigh, eigh_tridiagonal, solve
from scipy.linalg.lapack import dpotrf, dpotri
from scipy.sparse.linalg import LinearOperator, gmres

E0, L, DELTA = 5., 9.7, 1/8
HOPS = (.08/3, .08)
GAPS = (0., .25, 1., 5.)


def return_probability(steps):
    """Probability that a simple random walk on the infinite cubic lattice returns."""
    if steps % 2:
        return 0.
    half = steps//2
    # Split the half steps among axes. Positive and negative counts agree.
    walks = sum((comb(half, i)*comb(half-i, j))**2
                for i in range(half+1) for j in range(half-i+1))
    return comb(steps, half)*walks / 6**steps


def cubic_rule(nodes, J):
    """Apply symmetric Lanczos to the adjacency matrix from a delta at 0."""
    assert nodes >= 3 and J > 0
    v = np.zeros((2*nodes-1,)*3)
    v[(nodes-1,)*3] = 1.
    previous = np.zeros_like(v)
    bonds = []
    for _ in range(nodes-1):
        work = -previous
        for axis in range(3):
            w = work.swapaxes(0, axis)
            a = v.swapaxes(0, axis)
            w[1:] += a[:-1]
            w[:-1] += a[1:]
        # Bipartiteness makes all adjacency diagonal coefficients zero.
        beta = np.linalg.norm(work)
        bonds.append(beta)
        previous = beta*v
        v = work/beta

    diag = np.full(nodes, 6.)
    # Pin energy zero by setting the last Schur complement to zero.
    pivot = diag[0]
    for b in bonds[:-1]:
        pivot = 6.-b*b/pivot
    diag[-1] = bonds[-1]**2/pivot
    x, rot = eigh_tridiagonal(diag, -np.array(bonds))
    assert abs(x[0]) < 1.e-13 and 0 < x[1] < x[-1] < 12
    x[0] = 0.
    w = rot[0]**2
    for p in range(2*nodes-1):
        assert abs(w@((6.-x)/6.)**p-return_probability(p)) < 1.e-13
    return J*x, np.sqrt(w)


def line_rule(nodes, J):
    """Half-line control. Unit hopping before scaling with a Dirichlet left edge."""
    assert nodes >= 3 and J > 0
    diag = np.full(nodes, 2.)
    diag[-1] = (nodes-1)/nodes
    x, rot = eigh_tridiagonal(diag, -np.ones(nodes-1))
    assert abs(x[0]) < 1.e-13 and 0 < x[1] < x[-1] < 4.
    x[0] = 0.
    w = rot[0]**2
    for k in range(nodes):
        # Excursions returning to the endpoint are counted by Catalan numbers.
        actual = w@((2.-x)/2.)**(2*k)
        assert abs(actual-comb(2*k, k)/((k+1)*4**k)) < 1.e-13
    return J*x, np.sqrt(w)


def local(sites, nodes, J, geometry='cubic'):
    """One donor in the exterior energy basis and the active slab."""
    h = np.full(sites, 65/8)
    h[0], h[-1] = 1/8, 8.
    env, O = eigh_tridiagonal(h, np.ones(sites-1))
    assert abs(env[0]) < 1.e-13 and env[1] > 49/8
    env[0] = 0.
    rule = {'cubic': cubic_rule, 'line': line_rule}[geometry]
    eps, source = rule(nodes, J)
    # Group by environment, with the open channels first.
    free = (env[:, None] + np.r_[0., eps-DELTA]).ravel()
    X = np.zeros((nodes+1, nodes+1))
    X[0, 1:] = X[1:, 0] = source
    R = 2*np.outer(O[0], O[0])-np.eye(sites)
    active, U = eigh(np.diag(free)+np.kron(R, X), driver='evd')
    return free, active, U


def inverse_pos(a):
    """Real positive definite inverse, using only the upper triangle."""
    c, info = dpotrf(a, clean=1)
    assert info == 0
    half, info = dpotri(c, overwrite_c=1)
    assert info == 0
    return half + np.triu(half, 1).T


def slab(sites, nodes, J, energy, geometry='cubic'):
    """Boundary values for unit columns entering the first face of one slab."""
    f, g, U = local(sites, nodes, J, geometry)
    size, m = len(f), nodes+1
    wave = np.sqrt(20*(energy-f[:, None]-f)+0j)
    assert np.count_nonzero(wave.real) == m*m and wave[:m, :m].real.min() > 0
    R = np.empty((m, size, size), complex)
    Rc = np.empty((size-m, size, size))
    T = np.empty((m, m, size), complex)
    first = np.zeros_like(wave)
    defect = 0.
    eye = np.eye(size)
    for j, s in enumerate(f):
        live = j < m
        a = -1j*wave[j] if live else wave[j].imag
        z = 20*(g+s-energy)
        q = np.sqrt(abs(z))
        assert q.min() > 1.e-7 and (live or z.min() > 0)
        scale = q*L
        assert np.all(abs(np.sin(scale[z < 0])) > 1.e-9)
        diag = q/np.where(z > 0, np.tanh(scale), np.tan(scale))
        cross = q/np.where(z > 0, np.sinh(scale), np.sin(scale))
        A = (U*diag)@U.T+np.diag(a)
        B = (U*cross)@U.T
        # A u - B v = 2 diag(a), A v - B u = 0.
        if live:
            link = solve(A, B, assume_a='gen', check_finite=False)
            u = solve(A-B@link, eye*(2*a), assume_a='gen', check_finite=False)
            v = link@u
            R[j] = u-eye
            T[j] = v[:m]
            if j == 0:
                first[0] = v[:, 0]
            k = wave[j, :m].real
            rr, tt = R[j, :m, :m], T[j, :, :m]
            gram = rr.conj().T@(k[:, None]*rr)+tt.conj().T@(k[:, None]*tt)
            defect = max(defect, np.max(abs(gram-np.diag(k))))
        else:
            link = inverse_pos(A)@B
            Rc[j-m] = inverse_pos(A-B@link)*(2*a)-eye
    return wave, R, Rc, T, first, defect, f[:m].copy()


def apply(blocks, signal):
    """Independent slice products. Avoid copying all real blocks to complex."""
    if blocks.dtype == np.float64:
        re = np.ascontiguousarray(signal.real)
        im = np.ascontiguousarray(signal.imag)
        return (blocks@re[:, :, None])[:, :, 0]+1j*(blocks@im[:, :, None])[:, :, 0]
    return (blocks@signal[:, :, None])[:, :, 0]


def match(model, d, kinetics=False):
    """Use B for the row index and A for the column index on both passes."""
    wave, R, Rc, T, first, defect, levels = model
    m = R.shape[0]
    G = np.exp(1j*d*wave)
    source = np.stack([np.zeros_like(wave), G*first])

    def reflect(signal):
        return np.vstack([apply(R, signal[:m]), apply(Rc, signal[m:])])

    def equations(v):
        x, y = v.reshape(source.shape)
        return np.stack([x-G*reflect(y.T).T, y-G*reflect(x)]).ravel()

    mat = LinearOperator((source.size, source.size), matvec=equations, dtype=complex)
    out, info = gmres(mat, source.ravel(), rtol=2.e-14, restart=28, maxiter=12)
    assert info == 0
    res = np.max(abs(equations(out)-source.ravel()))
    x, y = out.reshape(source.shape)
    left = apply(T, x[:m])
    left[0] += R[0, :m, 0]
    right = apply(T, y.T[:m]).T

    velocity = wave[:m, :m].real/wave[0, 0].real
    left = velocity*abs(left)**2
    right = velocity*abs(right)**2

    def currents(p):
        return [p[0, 0], p[0, 1:].sum(), p[1:, 0].sum(), p[1:, 1:].sum()]

    row = np.array(currents(left)+currents(right))
    assert np.all(row > 0.)
    err = abs(row.sum()-1)
    assert max(err, defect, res) < 1.e-9
    if kinetics:
        # Kinetic energy above each pair's threshold, with D assigned zero.
        eps = levels[1:]+DELTA
        assert np.min(eps) >= 0

        def moments(p):
            joint = p[1:, 1:]
            return [p[:, 1:].sum(axis=0)@eps, eps@p[1:, :].sum(axis=1),
                    joint.sum(axis=0)@eps, eps@joint.sum(axis=1)]

        flux = np.array(moments(left)+moments(right))
        p = row[:4]+row[4:]
        kinetic = flux[0]+flux[1]+flux[4]+flux[5]
        surplus = DELTA*(p[1]+p[2]+2*p[3])
        final_source = np.sum((left+right)*wave[:m, :m].real**2)/20
        assert abs(final_source+kinetic-surplus-wave[0, 0].real**2/20) < 1.e-10
        row = np.r_[row, flux]
    return row, (defect, res, err)


def run(sites, nodes, J, energy=E0, geometry='cubic', kinetics=False):
    """Return the eight currents per gap. Optionally append kinetic moments."""
    start = perf_counter()
    model = slab(sites, nodes, J, energy, geometry)
    worst = np.zeros(3)
    rows = {}
    for d in GAPS:
        row, errors = match(model, d, kinetics)
        rows[d] = row
        worst = np.maximum(worst, errors)
    print(sites, nodes, J, energy, 'max local flux defect, gap residual, total defect',
          *worst, 'seconds', round(perf_counter()-start, 2), file=sys.stderr, flush=True)
    return rows


def packet(sites, nodes, J, geometry='cubic', kinetics=False):
    """Average over the flat incident energy density on [4.999, 5.001]."""
    samples = [run(sites, nodes, J, E0+i*.0005, geometry, kinetics) for i in (-2, -1, 0, 1, 2)]
    rows = {}
    worst = 0.
    for d in GAPS:
        arr = np.array([s[d] for s in samples])
        row = np.array([7, 32, 12, 32, 7])@arr/90.
        lower = np.array([1, 4, 1])@arr[::2]/6.
        worst = max(worst, np.max(abs(row-lower)))
        assert abs(row[:8].sum()-1.) < 1.e-10
        rows[d] = row
    print(sites, nodes, J, 'Boole vs Simpson', worst, file=sys.stderr, flush=True)
    assert worst < 1.e-8
    return rows


def summary(row):
    """Return joint probability and ratios, with conditioning after averaging."""
    a, b = np.split(row[:8], 2)
    ratios = [p[3]*p.sum()/((p[1]+p[3])*(p[2]+p[3])) for p in (a+b, a, b)]
    return [a[3]+b[3], *ratios]


def report(writer, kind, sites, nodes, J, rows, geometry):
    for d, row in rows.items():
        writer.writerow([kind, sites, nodes, J, d, *row, *summary(row), geometry])
    sys.stdout.flush()


def energy_report(writer):
    """Compute unnormalized kinetic moments and conditional means at E=5."""
    writer.writerow('geometry sites nodes J gap R00 RA RB RAB T00 TA TB TAB '
                    'RKA RKB RKAB_A RKAB_B TKA TKB TKAB_A TKAB_B '
                    'mean_A mean_B mean_AB_A mean_AB_B'.split())
    for geometry, J, s, n in [
        ('cubic', .08/3, 16, 14), ('line', .08, 16, 14),
        ('cubic', .08, 12, 28), ('line', .24, 12, 28),
    ]:
        rows = run(s, n, J, geometry=geometry, kinetics=True)
        for d, row in rows.items():
            p = row[:4]+row[4:8]
            means = (row[8:12]+row[12:16])/[p[1]+p[3], p[2]+p[3], p[3], p[3]]
            writer.writerow([geometry, s, n, J, d, *row, *means])
        sys.stdout.flush()


def main():
    if not __debug__:
        raise RuntimeError('Run Python with assertions enabled')
    writer = csv.writer(sys.stdout, lineterminator='\n')
    if sys.argv[1:] == ['--energy']:
        return energy_report(writer)
    if any(arg not in ('line', 'cubic') for arg in sys.argv[1:]):
        raise SystemExit('Use no arguments, cubic, line, or --energy')
    writer.writerow('kind sites nodes J gap R00 RA RB RAB T00 TA TB TAB PAB '
                    'ratio ratio_R ratio_T geometry'.split())
    for geometry, J, grids, average in [
        ('cubic', HOPS[0], [(8, 6), (12, 10), (16, 14), (20, 16), (24, 18)], (16, 14)),
        ('cubic', HOPS[1], [(10, 20), (10, 26), (10, 32), (12, 32), (14, 32), (16, 32)], (12, 28)),
        ('line', .24, [(10, 20), (10, 26), (10, 32), (12, 32), (14, 32), (16, 32)], (12, 28)),
    ]:
        if len(sys.argv) > 1 and geometry not in sys.argv[1:]:
            continue
        print('Geometry', geometry, 'J', J, file=sys.stderr)
        last = None
        for s, n in grids:
            rows = run(s, n, J, geometry=geometry)
            report(writer, 'stationary', s, n, J, rows, geometry)
            if last is not None:
                diff = max(np.max(abs(last[d]-rows[d])) for d in GAPS)
                print('Change from previous grid', diff, file=sys.stderr)
            last = rows
        assert diff < 1.e-9
        s, n = average
        report(writer, 'packet', s, n, J, packet(s, n, J, geometry), geometry)


if __name__ == '__main__':
    main()
