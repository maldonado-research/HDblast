"""Massive model B with rank-one dephasing in the occupation basis.

Run python3 -I -B kinetic.py alongside grid.py and grid_exact.py, or pass
--source DIR to point to their directory. All cutoffs below refer to the
fixed m=8 example. See kinetic.md for the proof and error estimates.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from runpy import run_path

TIMES = (20, 150, 300)


def bounds(scale):
    # Rate errors <=1000/S per edge, at most 32 edges and diagonal closure.
    gen = F(64000, scale)
    # Uniformization blocks of length 10 at rate 4. Use conditional Poisson
    # weights through 160 and bound the tail by a geometric series.
    tail = F(40**161, factorial(161))/(1-F(40, 162))
    floor = F(331*161, scale)
    err = 300*gen + 30*(2*tail+floor)
    assert err < F(1, 10**15)
    assert 20*err+F(320, scale) < F(1, 10**13)
    # Independent bound from full time-dependent dynamics to the chain.
    gamma = F(1, 10**6)
    bound = 19*gamma**2*(F(16*300, 3)*10**4+F(22, 7)*100)
    assert 2*bound < F('.00061')
    assert 20*bound+2*gamma**2*10*95 < F('.0061')


def transition(rows, delta, scale):
    """Return integer entries of 4*S times the stochastic jump matrix."""
    result = []
    for i, row in enumerate(rows):
        values = [(j, (2*h*h*scale)//(scale**2+(delta[i]-delta[j])**2))
                  for j, h in row]
        assert len(values) <= 32 and all(h > 0 for j, h in values)
        stay = 4*scale-sum(h for _, h in values)
        assert stay >= 0
        result.append(values+[(i, stay)])
    for i, row in enumerate(result):
        assert all(dict(result[j])[i] == h for j, h in row)
    return result


def block(matrix, p, scale, weights):
    # Apply the nonnegative polynomial without rounding its inner sum.
    out = [weights[0]*z for z in p]
    for w in weights[1:]:
        p = [sum(a*p[j] for j, a in row)//(4*scale) for row in matrix]
        out = [a+w*z for a, z in zip(out, p)]
    normalizer = sum(weights)
    return [a//normalizer for a in out]


def certify(exact, lam):
    scale = exact['S']
    start, rows, delta, obs = exact['system'](lam)
    population = [0]*len(rows)
    population[start] = scale
    matrix = transition(rows, delta, scale)
    weights = [40**j*(factorial(160)//factorial(j)) for j in range(161)]
    result = {}
    # N, N_d, donor loss, daughter energy, total noise contribution.
    labels = [obs[0], obs[1], [obs[2][start]-z for z in obs[2]], obs[6], delta]
    assert all(max(map(abs, values)) < 20*scale for values in labels)
    for t in range(10, max(TIMES)+1, 10):
        population = block(matrix, population, scale, weights)
        if t in TIMES:
            assert 0 <= scale-sum(population) <= 30*161*331
            result[t] = [F(sum(v*p for v, p in zip(label, population)), scale**2)
                         for label in labels]
    return result


def independent(grid, lam, result):
    """Sparse exponential, with separate energy currents on the two edge sets."""
    import numpy as np
    from scipy.sparse import bmat, csr_matrix, diags
    from scipy.sparse.csgraph import connected_components
    from scipy.sparse.linalg import expm_multiply

    states, c, s = grid['graph']('B')
    energy, n, delta = grid['measurements']('B', 1.)
    initial = np.eye(len(states))[0]

    def generator(m):
        a = m.tocoo(copy=True)
        a.data = 2*a.data**2/(1+(delta[a.row]-delta[a.col])**2)
        return a.tocsr()-diags(np.asarray(a.sum(axis=0)).ravel())

    lc, ls = generator(c), generator(s)
    l = lc+lam*ls
    assert (l-l.T).nnz == 0 and c.multiply(s).nnz == 0
    parity = (n[1]+n[3]/2) % 2
    v = (c+s).tocoo()
    assert np.all(parity[v.row] != parity[v.col])
    # Check the first changes in the classical series.
    if lam:
        two = lc @ (lc @ initial)
        three = ls @ two
        assert np.all(ls @ initial == 0) and np.all(ls @ (lc @ initial) == 0)
        assert abs(n[1] @ three) < 1e-12
        print('Leading changes N/clock^4 and energy/clock^3:',
              n[1] @ (lc @ three)/24, delta @ three/6)
        assert n[1] @ (lc @ three) > 0 and delta @ three < 0
    labels = np.array([n[1], n[3], energy[0, 0]-energy[0],
                       energy[1:].sum(axis=0), delta])
    currents = csr_matrix(np.array([delta @ lc, lam*(delta @ ls)]))
    augmented = bmat([[l, None], [currents, csr_matrix((2, 2))]], format='csr')
    worst = 0.
    for t in TIMES:
        out = expm_multiply(t*augmented, np.r_[initial, 0., 0.])
        p, work = out[:-2], out[-2:]
        assert min(p) > -1e-12 and abs(sum(p)-1) < 1e-10
        assert abs(delta @ p-sum(work)) < 1e-10
        worst = max(worst, max(abs(labels @ p-np.array(result[t], float))))
        print(lam, t, *(f'{float(x):.9f}' for x in result[t]),
              *(f'{x:.9f}' for x in work))
    assert worst < 1e-10
    print('Maximum difference from integer calculation', worst)
    classes = connected_components(l, directed=False)[1]
    active = classes == classes[0]
    assert sum(active) == (331 if lam else 16)
    eq = active.astype(float)/sum(active)
    assert np.linalg.norm(l @ eq) < 1e-14
    print('Uniform limit', lam, 'states', sum(active),
          *(f'{x:.9f}' for x in labels @ eq))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=Path(__file__).resolve().parent)
    root = parser.parse_args().source
    exact, grid = (run_path(str(root / name)) for name in ('grid_exact.py', 'grid.py'))
    bounds(exact['S'])
    print('lambda clock N N_d donor_loss E_out noise noise_cubic noise_scatter')
    off, on = [certify(exact, lam) for lam in (0, 1)]
    for lam, result in enumerate((off, on)):
        independent(grid, lam, result)
    for t in TIMES:
        x, y = off[t], on[t]
        # Allow the classical approximation error and the certificate error.
        margin = F('.006101')
        assert y[0]-x[0] > F('.05') and y[2]-x[2] > 2*margin
        if t == 20:
            assert x[3]-y[3] > 2*margin and y[4] < -margin < margin < x[4]
        else:
            assert y[3]-x[3] > 2*margin and min(x[4], y[4]) > margin
        assert (1 if t == 300 else -1)*(y[4]-x[4]) > 2*margin
        if t == 300:
            assert (y[4]-x[4])-(y[2]-x[2]) > 4*margin


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
