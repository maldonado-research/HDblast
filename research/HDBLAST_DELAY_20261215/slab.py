"""Box sequence with a fixed accepted momentum region. No sampling."""
from fractions import Fraction as F
from math import factorial, pi, sqrt
from pathlib import Path
import runpy

import numpy as np


def finite(m):
    # Integer lattice exact membership, degeneracies counted by convolution
    # of the transverse squares. No angular smoothing at the boundary.
    t = np.arange(-25*m, 25*m+1, dtype=np.int64)**2
    multiplicity = np.bincount((t[:, None]+t[None, :]).ravel())
    transverse = np.flatnonzero(multiplicity)
    count, total = 0, 0.
    for z in range(m+1):
        radius2 = transverse+z*z
        mask = ((23*m)**2 <= radius2) & (radius2 <= (25*m)**2)
        weights = (1 if z == 0 else 2)*multiplicity[transverse[mask]]
        count += int(weights.sum())
        total += (weights/np.sqrt(radius2[mask])).sum()
    # Dividing h²/(2(2π)³) times the sum by d²/(2π²).
    ratio = total/(8*pi*m*m)
    radius = sqrt(3)/(2*m)
    lo = (1-radius/23)*(1-radius)*(1-1/(2*m))
    hi = (1+radius/23)*(1+radius)*(1+1/(2*m))
    assert lo <= ratio <= hi
    return count, lo, ratio, hi


def compare():
    """Direct shared vs separate evolution in common occupation coordinates."""
    ref = runpy.run_path(str(Path(__file__).with_name('overlap.py')))
    shared = np.asarray(ref['build']())
    separate = np.sign(shared)  # strip the positive sqrt(1+n_other) factors
    count = (ref['bp']+ref['bm'])[ref['ACTIVE']]
    initial = ref['ket'](1,1,1, 0,0, 0,0, 0,0)
    rng = np.random.default_rng(412)
    largest = 0.
    for _ in range(32):
        bound = 0.
        integrated = 0.
        states = [initial, initial]
        for step in range(6):
            g = (rng.normal(size=(3, 2))+1j*rng.normal(size=(3, 2)))/(12 if _ < 16 else 120)
            cap = (sqrt(2)-1)*np.dot([1, 1, sqrt(2)], np.max(abs(g), axis=1))
            bound += cap
            integrated += cap/(sqrt(2)-1)
            generators = []
            for j, terms in enumerate((shared, separate)):
                block = np.einsum('ij,ijkl->kl', g, terms)
                generators.append(block+block.conj().T)
                e, v = np.linalg.eigh(generators[-1])
                states[j] = v @ (np.exp(-1j*e)*(v.conj().T @ states[j]))
            assert max(abs(np.linalg.eigvalsh(generators[0]-generators[1]))) <= cap+1e-13
            p, q = [np.bincount(count, weights=abs(psi)**2) for psi in states]
            tv = .5*abs(p-q).sum()
            distance = np.linalg.norm(states[0]-states[1])
            assert tv <= distance+1e-13 and distance <= bound+1e-13
            assert tv <= integrated**2+1e-13
            largest = max(largest, tv)
    assert largest > 1e-5
    print('32 shared versus independent tests, largest sampled count distance', largest)


def main():
    compare()
    arctan = runpy.run_path(str(Path(__file__).with_name('volume.py')))['arctan_interval']
    lower = 16*arctan(5)[0]-4*arctan(239)[1]
    u = F('98.064')
    limit = (u/(98*lower))**2  # upper estimate for 2L²
    assert limit < 2*F('0.225227')**2
    tails = [limit**j/factorial(j)**2 for j in [1, 2, 3]]
    assert sum(tails) < F('0.104056') and tails[2] < F('0.00002901')
    root2_hi = F('1.414213563')
    assert root2_hi**2 > 2
    assert ((root2_hi-1)*u)**2 < F('0.005488')**2*F(23,98)*(196*lower)**3
    assert u**2 < F('0.00017551')*F(23,98)*(196*lower)**3
    assert F('0.00017551')/32**3 < F('5.36e-9')
    print('m, mode count, lower, ratio, upper, count distance cap')
    for m in (1, 2, 4, 8, 16, 32):
        count, lo, ratio, hi = finite(m)
        print(m, count, f'{lo:.6f}', f'{ratio:.6f}', f'{hi:.6f}', 0.005488/m**1.5)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
