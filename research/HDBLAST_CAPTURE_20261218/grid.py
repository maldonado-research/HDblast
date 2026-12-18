"""Dirichlet-box diagonalization and full channel matching at a point contact.

Run python3 -I -B grid.py to validate grid.csv. Add --write to regenerate it.
"""
import argparse
import csv
from fractions import Fraction as Q
from math import pi, sin, sqrt
import os
from pathlib import Path

for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, solve
from scipy.optimize import brentq
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from scipy.special import ellipe, ellipkm1, roots_legendre

A, D = .48, .125
J, G = A/6, sqrt(A*D)
E, OMEGA, LAMBDA = 2.25, 1., 2.
SPLITS = (0., .00125)
SIZES = (2, 3, 4, 6, 8, 10, 12)
HEAD = ('s h modes L Y R T P mean_loss conditional_loss outgoing_kinetic '
        'norm_defect energy_defect jump_residual beam bound free donor '
        'bound_energy free_energy atom_kernel').split()


def transverse(s):
    """Project the open transverse square onto normalized symmetry orbits."""
    y, z = np.indices((2*s-1, 2*s-1))
    y, z = abs(y-s+1), abs(z-s+1)
    low, high = np.minimum(y, z), np.maximum(y, z)
    index = high*(high+1)//2+low
    multiplicity = np.bincount(index.ravel())
    size = s*(s+1)//2
    assert len(multiplicity) == size and multiplicity[0] == 1
    assert multiplicity.sum() == (2*s-1)**2
    counts = np.zeros((size, size))
    for labels in (index, index.T):
        np.add.at(counts, (labels[:-1], labels[1:]), 1.)
    return (counts+counts.T)/np.sqrt(np.outer(multiplicity, multiplicity))


def hamiltonian(s, h, reduced=True):
    """Two donor sites and one common lattice, with fixed on-site energy 6J."""
    if reduced:
        across = transverse(s)
        axis = 0
    else:
        # Small, unprojected Cartesian control for the orbit reduction.
        n = 2*s-1
        chain = np.diag(np.ones(n-1), 1)
        chain += chain.T
        across = np.kron(chain, np.eye(n))+np.kron(np.eye(n), chain)
        axis = (n*n)//2
    m = len(across)
    N = 2+2*s*m
    H = np.zeros((N, N))
    block = A*np.eye(m)-J*across
    for j in range(2*s):
        start = 2+j*m
        H[start:start+m, start:start+m] = block
        if j > 0:
            ids = start+np.arange(m)
            H[ids-m, ids] = H[ids, ids-m] = -J
    for donor, split in enumerate((h, -h)):
        site = 2+(s-1+donor)*m+axis
        H[donor, donor] = D+split
        H[donor, site] = H[site, donor] = G
    return H


def match(levels, odd, energy=E):
    """Solve for all contact amplitudes including excitation back into vacuum."""
    k = np.sqrt(np.r_[energy, (energy-OMEGA)-levels])
    assert np.all(k > 0)
    n = len(k)
    # C[0,j] = C[j,0] = lambda*odd[j-1]. The other entries vanish.
    # Eliminate nonzero channel indices first, avoiding dense fill-in.
    indices = np.arange(n)
    j = indices[1:]
    zero = np.zeros_like(j)
    data = np.r_[2j*k, -LAMBDA*odd, -LAMBDA*odd]
    matrix = csc_matrix((data, (np.r_[indices, j, zero], np.r_[indices, zero, j])))
    order = np.r_[j, 0]
    factor = splu(matrix[order, :][:, order], permc_spec='NATURAL',
                  diag_pivot_thresh=0.)
    # Two incoming plane waves. The second has only excitation components
    # and carries the same total current as the incident vacuum column.
    inc = np.zeros((n, 2))
    inc[0, 0] = 1.
    inc[1:, 1] = odd/k[1:]
    inc[:, 1] *= sqrt(k[0]/(k@inc[:, 1]**2))
    rhs = 2j*k[:, None]*inc
    transmitted = np.empty_like(rhs)
    transmitted[order] = factor.solve(rhs[order])
    if n < 300:
        dense = solve(matrix.toarray(), rhs, assume_a='gen')
        np.testing.assert_allclose(transmitted, dense, atol=5.e-13, rtol=0.)
    reflected = transmitted-inc
    jump = 2j*k[:, None]*reflected
    jump[0] -= LAMBDA*(odd@transmitted[1:])
    jump[1:] -= LAMBDA*odd[:, None]*transmitted[0]
    residual = np.max(abs(jump))
    gram = sum(u.conj().T@(k[:, None]*u) for u in (reflected, transmitted))
    assert np.max(abs(gram/k[0]-np.eye(2))) < 1.e-11

    left, right = (k/k[0]*abs(u[:, 0])**2 for u in (reflected, transmitted))
    R, T = left[0], right[0]
    products = left[1:]+right[1:]
    P = products.sum()
    reverse = abs(reflected[0, 1])**2+abs(transmitted[0, 1])**2
    assert abs(reverse-P) < 1.e-11
    loss = products@(OMEGA+levels)
    kinetic = (left+right)@(k*k)
    norm_defect = abs(R+T+P-1)
    energy_defect = abs(loss+kinetic-energy)
    assert max(norm_defect, energy_defect, residual) < 1.e-11
    assert R > 0 and T > 0 and P > 0 and 0 < loss < energy
    assert abs(left[1:].sum()-P/2) < 1.e-13
    weights = odd**2
    L = weights@(1/k[1:])
    Y = weights@k[1:]
    assert abs(loss/P-(energy-Y/L)) < 1.e-11
    return np.array([L, Y, R, T, P, loss, loss/P, kinetic,
                     norm_defect, energy_defect, residual])


def spectrum(s, h, reduced=True):
    H = hamiltonian(s, h, reduced)
    levels, modes = eigh(H, driver='evd', check_finite=False)
    odd = (modes[0]-modes[1])/sqrt(2.)
    weights = odd**2
    assert abs(weights.sum()-1.) < 1.e-13
    assert abs(weights@levels-D) < 1.e-13
    assert abs(weights@((levels-D)**2)-G**2-h**2) < 1.e-13
    return levels, odd


def run(s, h, reduced=True):
    return match(*spectrum(s, h, reduced))


def check_bounds():
    """Rational checks for the uniform box error estimates in grid.md."""
    a, d, split = Q('0.48'), Q('0.125'), Q('0.00125')
    assert SIZES[-1] == 12
    # Bound both signs of the normalized cubic adjacency resolvent.
    for c, margin in [(1+Q('.10')/a, d-split+Q('.10')),
                      (Q('.98')/a-1, Q('.98')-d-split)]:
        assert c > 1 and d*(1/c+1/(6*c*(c-1))) < margin
    # The Legendre generating parameter u is at most rho.
    emin, emax = Q('2.24'), Q('2.26')
    radius, center = Q('.54'), Q('.44')
    rho, leading = Q('.389'), Q('1.201')
    assert (rho+1/rho)/2 < (emin-1-center)/radius
    assert 2*rho/radius < leading**2
    degree = 2*SIZES[-1]+1
    lerr = 2*leading*rho**(degree+1)/(1-rho)
    yerr = (emax-Q('.90'))*lerr/rho
    scale = Q('1.167')
    assert scale**2 > emax-Q('.90')
    assert Q('1.338')**2*emin > 4
    perr = Q('1.338')*lerr
    conditional = scale*yerr+scale**3*lerr
    loss = emax*perr+conditional/2
    assert lerr < Q('8.58e-11') and yerr < Q('3.00e-10')
    assert perr < Q('1.15e-10') and conditional < Q('4.87e-10')
    assert loss < Q('5.03e-10')
    print('Uniform box bounds for L, Y, R/T/P, conditional and mean loss')
    print(*map(float, (lerr, yerr, perr, conditional, loss)))


def angular(y, derivative=False):
    """Infinite cubic lattice transform at -y or its negative x=y/a derivative."""
    assert y >= 0 and (not derivative or y > 0)

    def integrand(u):
        v = 1.5*y/A+sin(.5*pi*u*u)**2
        if derivative:
            return 9*u/pi*ellipe(1/(1+v)**2)/(v*(2+v))
        return 6*u/pi*ellipkm1(v*(2+v)/(1+v)**2)/(1+v)

    result, err = quad(integrand, 0., 1., epsabs=2.e-13, epsrel=2.e-13)
    assert err < 1.e-11
    return result


def atom(h):
    """One accessible atom of the infinite target. No box eigenstate is selected."""
    if h == 0:
        z = 1/(1+D*angular(0.)/A)
        return 0., z, z

    def donor_block(y):
        x, w = y/A, angular(y)
        return np.array([[2*D+y-D*(2+x)*w, h], [h, y+D*x*w]])

    y = brentq(lambda t: np.linalg.eigvalsh(donor_block(t))[0], .01, .1, xtol=1.e-15)
    vals, vec = np.linalg.eigh(donor_block(y))
    assert abs(vals[0]) < 1.e-13 and vals[1] > 0
    even, odd = vec[:, 0]**2
    x, w, b = y/A, angular(y), angular(y, derivative=True)
    z = 1/(1+(D/A)*(even*((2+x)*b-w)+odd*(w-x*b)))
    return -y, z*odd, z


def resolve(values, energy, pole):
    """Split the inclusive current using only the infinite-lattice atom data."""
    e, m, z = pole
    T, P, loss = values[3:6]
    kernel = LAMBDA**2*T/(2*sqrt(energy*(energy-OMEGA-e)))
    bound = kernel*m
    deposit = bound*(OMEGA+e)
    assert 0 < bound < P and 0 < deposit < loss
    return np.r_[values, bound, P-bound, z*bound, deposit, loss-deposit, kernel]


def packet(model, pole, order):
    nodes, w = roots_legendre(order)
    samples = [resolve(match(*model, energy), energy, pole) for energy in E+.01*nodes]
    result = (w/2)@np.array(samples)
    # Conditional loss is a ratio of averaged currents.
    result[6] = result[5]/result[4]
    result[8] = abs(sum(result[2:5])-1)
    result[9] = abs(result[5]+result[7]-E)
    result[10] = max(sample[10] for sample in samples)
    return result


def compute():
    rows = []
    for h in SPLITS:
        pole = atom(h)
        last, last_packet = None, None
        print('h, accessible atom energy, odd mass, donor weight', h, *pole)
        for s in SIZES:
            model = spectrum(s, h)
            values = resolve(match(*model), E, pole)
            if s <= 3:
                plain = run(s, h, reduced=False)
                np.testing.assert_allclose(plain, values[:11], atol=5.e-13, rtol=0.)
            n = len(model[0])
            delta = np.max(abs(values-last)) if last is not None else 0.
            print('Size, modes, shift, norm defect', s, n, delta, values[8])
            if s >= 8:
                assert delta < 1.e-10
            rows.append([s, h, n, *values[:11], 'center', *values[11:]])
            last = values
            if s in (8, SIZES[-1]):
                average = packet(model, pole, 8)
                low = packet(model, pole, 4)
                diff = np.max(abs(low-average))
                print('Packet size, quadrature change', s, diff)
                assert diff < 1.e-11
                if last_packet is not None:
                    shift = np.max(abs(average-last_packet))
                    print('Packet box change', shift)
                    assert shift < 1.e-10
                rows.append([s, h, n, *average[:11], 'packet', *average[11:]])
                last_packet = average
        print('Center L, Y, R, T, P, loss, conditional, outgoing', *last[:8])
        print('Packet L, Y, R, T, P, loss, conditional, outgoing', *last_packet[:8])
    return rows


def compare(rows, reference):
    """Maximum distance to the independent rational intervals, up to roundoff."""
    final = {}
    for record in rows:
        row = dict(zip(HEAD, record))
        if row['s'] == SIZES[-1]:
            final[row['beam'], row['h']] = row
    discrepancies = {}
    with reference.open(newline='') as f:
        for item in csv.DictReader(f):
            beam, h, name = item['beam'], float(item['h']), item['quantity']
            key = {'excited': 'P', 'loss': 'mean_loss'}.get(name, name)
            value = final[beam, h][key]
            lo, hi = float(item['lower']), float(item['upper'])
            assert lo <= hi
            discrepancies[beam, h, name] = max(lo-value, value-hi, 0.)
    assert len(discrepancies) == 44
    error = max(discrepancies.values())
    print('Largest distance to capture.csv intervals', error)
    assert error < 1.e-11


def main():
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    parser.add_argument('--capture', type=Path, help='Path to the rational capture table')
    args = parser.parse_args()
    path = Path(__file__).with_suffix('.csv')
    check_bounds()
    rows = compute()
    reference = args.capture or path.with_name('capture.csv')
    if args.capture or reference.is_file():
        compare(rows, reference)
    if args.write:
        with path.open('w', newline='') as f:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(HEAD)
            writer.writerows(rows)
    with path.open(newline='') as f:
        reader = csv.reader(f)
        assert next(reader) == HEAD
        saved = list(reader)
    assert len(saved) == len(rows)
    for record, expected in zip(saved, rows):
        assert len(record) == len(HEAD)
        for key, a, b in zip(HEAD, record, expected):
            if key == 'beam':
                assert a == b
            else:
                assert abs(float(a)-b) < 1.e-11
    print('All box and contact checks passed')


if __name__ == '__main__':
    main()
