"""Finite-grid sensitivity of two-channel inversion for specified input errors."""
from pathlib import Path
import runpy
from types import SimpleNamespace
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
inv = SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name("inverse.py"))))


def sensitivity(n):
    # Take absolute errors scaled to the maximum reference perturbation
    # coefficient in each channel, not the much smaller changes.
    x, ref, _ = inv.m.solve(n)
    p0, e0 = [max(abs(ref[k])) for k in ('power','electric')]
    scale = np.array([p0,e0])[:,None]
    # The start is fixed. Excite each of the 2(n-1) remaining samples.
    a = 1.e-4
    columns = []
    for v in np.eye(2*n).reshape(2*n,2,n):
        if not v[:,0].any():
            columns.append(np.array(inv.infer(*(v*scale*a)))/a)
    matrix = np.stack(columns, axis=2)
    block = np.split(matrix, 2, axis=2)
    total = abs(matrix).sum(axis=-1)
    amount = max(abs(x['boundary']))
    # Replay the actual sign pattern attaining each worst row.
    for i in range(2):
        row = total[i].argmax()
        signs = np.sign(matrix[i,row]).reshape(2, n-1)
        pattern = a*scale*np.pad(signs, ((0,0),(1,0)))
        measured = np.array(inv.infer(*pattern))
        assert abs(measured[i,row]/a-total[i,row]) < 1e-11
    j = total[1].max()
    gain = total[0].max()
    print('n', n, 'reference', p0, e0, 'wall amplitude', amount)
    print('max row sums by block (drive, wall) x (power, tide)',
          np.array([abs(v).sum(axis=-1).max(axis=1) for v in block]).T)
    print('joint gains', gain, j, 'wall 10% budget', .1*amount/j)
    # A distinction between two nonzero collision rates is a smaller target.
    other = inv.m.solve(n, gamma=3.)[0]
    free = inv.m.solve(n, gamma=0.)[0]
    contrast = max(abs(other['boundary']-free['boundary']))
    print('Gamma 3 vs 0, max separation', contrast,
          'half separation budget', .5*contrast/j)
    return np.array([gain,j,amount,contrast])


if __name__ == '__main__':
    lo, mid, hi = map(sensitivity, (21,29,37))
    assert max(abs(mid/hi-1)) < .03 and max(abs(lo/hi-1)) < .05
