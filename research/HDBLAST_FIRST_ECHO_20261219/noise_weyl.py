"""Finite-grid response to two-channel errors, using curvature transport."""
from pathlib import Path
from types import SimpleNamespace
import runpy
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

inv = SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name("inverse_weyl.py"))))
FIELDS = ('wall_G', 'wall_w', 'rest_w', 'emitter_w')


def sensitivity(n):
    """Use the reference channel maxima and hold the first sample fixed."""
    t, base, dx, _, boundary, _ = inv.curv.solve(n=n)
    scale = np.array([max(abs(base['proper'])),
                      max(abs(inv.electric_from_core(t, base, 2)))])[:,None]

    def reconstruct(power, electric):
        out = inv.recover(power, electric)
        return np.stack([out[k] for k in FIELDS])

    a = 1.e-4
    cols = []
    for v in np.eye(2*n).reshape(2*n,2,n):
        if not v[:,0].any():
            cols.append(reconstruct(*(a*scale*v))/a)
    matrix = np.stack(cols, axis=2)
    total = abs(matrix).sum(axis=-1)
    for i in range(len(FIELDS)):
        row = total[i].argmax()
        signs = np.sign(matrix[i,row]).reshape(2,n-1)
        pattern = a*scale*np.pad(signs, ((0,0),(1,0)))
        replay = reconstruct(*pattern)
        assert abs(replay[i,row]/a-total[i,row]) < 1e-10

    def profile(change, truth):
        z = reconstruct(change['proper'], inv.electric_from_core(t, change, 2))
        assert max(abs(z[1]-truth)) < 1e-10
        return z

    signal = abs(profile(dx, boundary)).max(axis=1)
    templates = []
    for gamma in (0.,3.):
        _, _, gas, _, b, _ = inv.curv.solve(n=n, gamma=gamma)
        templates.append(profile(gas,b))
    contrast = abs(templates[1]-templates[0]).max(axis=1)
    gains = total.max(axis=1)
    print('n', n, 'scales', scale.ravel())
    print('output  gain  signal  contrast  10% budget  half-contrast budget')
    result = np.column_stack((gains, signal, contrast,
                              .1*signal/gains, .5*contrast/gains))
    for field, values in zip(FIELDS, result):
        print(field, *(format(x,'.7g') for x in values))
    return result


if __name__ == '__main__':
    lo, mid, hi = map(sensitivity, (21,29,37))
    assert np.max(abs(mid/hi-1)) < .03 and np.max(abs(lo/hi-1)) < .05
