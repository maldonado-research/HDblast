"""Independent sparse exponential checks for the finite-reservoir example.

Run python3 -I -B independent.py. Pass --csv to emit the per-run curves.
Only the original momentum graph and free energies come from grid.py.
All percentages and signs reported here are floating-point diagnostics.
"""
import argparse
import csv
from pathlib import Path
from runpy import run_path
import sys

# The archived grid sets the BLAS thread limit before importing NumPy.
grid = run_path(str(Path(__file__).resolve().parents[1] /
                    'HDBLAST_TRANSFER_20261215' / 'grid.py'))

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply


STATES, CUBIC, SCATTER = grid['graph']('B')
ENERGY, COUNT, DEFECT = grid['measurements']('B', 1.)
OBS = np.column_stack((COUNT[1], ENERGY[1:].sum(axis=0),
                       ENERGY[0, 0]-ENERGY[0], DEFECT))
REPORT = (1., 31/8, 5., 10., 20., 50., 100., 150., 300.)


def degeneracy(n):
    real = n*((20-DEFECT)/20)**2
    d = np.floor(real+.5).astype(int)
    assert d[0] == n and min(d) > 0 and min(20-DEFECT) > 0
    assert max(abs(d-real)) < .4999
    return d


def generator(d, model, scattering):
    """Construct a column generator. Labels never change in the aligned bath.

    In the explicit lift the states at i are (i,1),...,(i,d[i]). The
    aligned lift groups consecutive labels with identical available
    vertices, including initially inaccessible labels needed for resets.
    """
    graph = (CUBIC+scattering*SCATTER).tocoo()
    i, j = graph.row, graph.col
    r = 2*graph.data**2 / (1+4*graph.data**2)
    if model == 'scrambled':
        preimage = np.arange(len(d))
        width = d
        r *= np.minimum(1, d[j]/d[i])
    else:
        assert model in ('aligned', 'explicit')
        ends = np.unique(d) if model == 'aligned' else np.arange(1, max(d)+1)
        sizes = np.diff(ends, prepend=0)
        count = np.searchsorted(ends, d)+1
        off = np.cumsum(count)-count
        preimage = np.repeat(np.arange(len(d)), count)
        width = sizes[np.arange(len(preimage))-off[preimage]]
        # Every momentum edge acts separately on the common prefix.
        copies = np.minimum(count[i], count[j])
        ordinal = np.arange(sum(copies))-np.repeat(np.cumsum(copies)-copies, copies)
        i = np.repeat(off[i], copies)+ordinal
        j = np.repeat(off[j], copies)+ordinal
        r = np.repeat(r, copies)
    mat = coo_matrix((r, (j, i)), shape=(len(width),)*2).tocsr()
    mat -= diags(np.asarray(mat.sum(axis=0)).ravel())
    assert np.all(np.bincount(preimage, width) == d)
    assert max(abs(mat@width)) < 1e-10
    initial = width*(preimage == 0)/d[0]
    assert abs(sum(initial)-1) < 1e-13
    return mat, initial, preimage, width


def marginal(p, preimage):
    assert abs(p.sum()-1) < 1e-10 and p.min() > -1e-12
    return np.bincount(preimage, p, minlength=len(STATES))


def curves(d, model, scattering, dense=False):
    """Advance the complete distribution, recording raw expectations."""
    mat, p, idx, _ = generator(d, model, scattering)
    result = {}

    def save(t, dist):
        mass = marginal(dist, idx)
        n, out, loss, exchange = mass@OBS
        assert abs(out-loss-exchange) < 1e-10
        result[t] = np.array((n, out, loss, exchange, mass[0]))

    if dense:
        for k, p in enumerate(expm_multiply(mat, p, start=0, stop=10, num=81)):
            save(k/8, p)
        start = 10.
    else:
        start = 0.
    for stop in REPORT:
        if stop > start:
            p = expm_multiply((stop-start)*mat, p)
            save(stop, p)
            start = stop
    return result


def reset(d, model, scattering, duration=31/8):
    """Erase the hidden label once at half time, without moving momentum."""
    mat, start, idx, w = generator(d, model, scattering)
    half = mat*(duration/2)
    p = expm_multiply(half, start)
    uniform = marginal(p, idx)[idx]*w/d[idx]
    out = expm_multiply(half, np.column_stack((p, uniform)))
    full, erased = [marginal(q, idx)[0] for q in out.T]
    # Reversibility in weights w gives the exact squared-distance identity.
    deficit = d[0]*np.sum((p-uniform)**2/w)
    assert abs(full-erased-deficit) < 1e-11
    return np.array([full, erased, deficit])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', action='store_true')
    args = parser.parse_args()
    writer = csv.writer(sys.stdout, lineterminator='\n')
    if args.csv:
        writer.writerow(('n', 'model', 'scattering', 'time', 'N', 'E_out',
                         'L', 'W', 'return'))
    else:
        print('n model time   changes from scattering in N, E_out, L, W')
    for n, cutoff in ((16, 14), (64, 58), (400, 361)):
        d = degeneracy(n)
        # Two of the six initial channels close above this threshold.
        mat, _, _, _ = generator(d, 'explicit', 0)
        hazard = -mat.diagonal()[:n]
        assert np.max(abs(hazard[:cutoff]-5/3)) < 1e-13
        assert np.max(abs(hazard[cutoff:]-7/6)) < 1e-13
        for model in ('aligned', 'scrambled'):
            runs = [curves(d, model, s, args.csv) for s in (0, 1)]
            if args.csv:
                for s, run in enumerate(runs):
                    for t, y in run.items():
                        writer.writerow((n, model, s, t, *y))
            for t in REPORT:
                change = runs[1][t][:4]-runs[0][t][:4]
                if t in (1, 31/8, 5):
                    assert change[0] > 0 and change[2] > 0 and change[3] < 0
                    expect_positive = t == 5 or (t == 31/8 and model == 'aligned')
                    assert change[1]*(1 if expect_positive else -1) > .009
                if not args.csv:
                    print(n, model, t, *(f'{x:+.10f}' for x in change))
            if n == 16:
                for s, run in enumerate(runs):
                    y = reset(d, model, s)
                    assert abs(y[0]-run[31/8][-1]) < 1e-11
                    if model == 'aligned':
                        explicit = reset(d, 'explicit', s)
                        assert max(abs(y-explicit)) < 1e-11 and y[-1] > 0
                    else:
                        assert y[-1] < 1e-20
                    if not args.csv:
                        print('Return, reset, deficit', model, s, *y)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
