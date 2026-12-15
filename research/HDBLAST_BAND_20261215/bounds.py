"""Integer evolution and rational interval tests. See certificate.md for the proof."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lattice

DEPTH, SEED, ORDER, P = 144, 32, 32, 2**49
GRID = 500
NODE = F(1, 10**6)   # per mean, already divided by four
PAD = F(1, 20000)    # per mean, includes interpolation and NODE


def budget():
    """Worst-case Euclidean errors in physical Hilbert space."""
    m = DEPTH-SEED+1
    spatial = F(1, 3**SEED) + 2*F(24**m, factorial(m))
    # exp(2.6)<15. A step has ORDER floor operations per component.
    trunc = F(13, 5)**ORDER/factorial(ORDER)
    per_step = 2*trunc + F(ORDER*15*80, P)
    error = spatial + F(80, P) + 158*per_step
    assert 2*5*DEPTH*4 < 80**2 and error < F(1, 10**7)
    assert 3*error*(2+error) < NODE
    assert NODE+F(44*2, 8*GRID**2) < PAD


class Family:
    """One detuning, all environments and both phases in a batch."""
    def __init__(self, delta):
        self.keys = list(product((3, 8), ('A', 'B'), (0, 1)))
        if delta == F(1, 8):
            self.keys.append((8, 'one', 0))
        self.delta = delta
        self.om = np.array([key[0] for key in self.keys], dtype=np.int64)
        self.ell = np.array([key[2] for key in self.keys], dtype=np.int64)
        self.d = np.array([1 if k == 'one' else 2 for _, k, _ in self.keys])
        self.g = np.array([{'A': 6, 'B': 2, 'one': 0}[k] for _, k, _ in self.keys])
        # G has diagonal d and off-diagonal g/4.
        self.diag = self.om[:, None, None]*np.ones((1, 5, DEPTH), dtype=np.int64)
        self.diag[:, :, 0] = 0
        self.r = np.array([1]+[-1]*(DEPTH-1), dtype=np.int64)
        self.n = np.array([0, 2, 1, 1, 2], dtype=np.int64)
        assert (8*delta).denominator == 1
        self.diag8 = 8*self.diag - int(8*delta)*self.n[None, :, None]
        self.psi = np.zeros((2, len(self.keys), 5, DEPTH), dtype=np.int64)
        for i, om in enumerate(self.om.tolist()):
            self.psi[0, i, 0, :SEED] = [P//(-om)**j for j in range(SEED)]

    @staticmethod
    def guard(x):
        # Check before every int64 product or sum. Absolute row sums < 160.
        assert x.dtype == np.int64 and x.min() >= -2**54 and x.max() <= 2**54

    def generator(self, x):
        """Eight times the Hamiltonian, self-adjoint in the Gram metric."""
        self.guard(x)
        v = self.diag8*x
        v[..., 1:] += 8*x[..., :-1]
        v[..., :-1] += 8*x[..., 1:]
        v[:, :, :2] += self.r*(
            (8*self.d[:, None, None])*x[:, :, 2:4]
            + (2*self.g[:, None, None])*x[:, :, 3:1:-1])
        v[:, :, 2:4] += (8*self.r)*x[:, :, :2]
        v[:, :, 1] += 8*self.ell[:, None]*x[:, :, 4]
        v[:, :, 4] += 8*self.ell[:, None]*x[:, :, 1]
        return v

    def step(self, denominator):
        """Degree 31, step 1/denominator, floor once per real component."""
        total = term = self.psi
        for k in range(1, ORDER):
            v = self.generator(term)
            v[0] *= -1
            term = v[::-1]//(8*denominator*k)
            self.guard(total)
            self.guard(term)
            total = total+term
        self.psi = total

    def means(self):
        """Exact quadratic forms on the fixed point vector, including 1-q²."""
        x = self.psi
        self.guard(x)
        env = x*self.diag
        env[..., 1:] += x[..., :-1]
        env[..., :-1] += x[..., 1:]
        y = 4*x
        y[:, :, 2:4] = (4*self.d[:, None, None]*x[:, :, 2:4]
                        + self.g[:, None, None]*x[:, :, 3:1:-1])
        y = y.astype(object)
        weights = (y*x).sum((0, 3))
        count = weights @ self.n.astype(object)
        energy = (y*env).sum((0, 2, 3))
        out = {}
        for i, key in enumerate(self.keys):
            om = key[0]
            norm = F(om*om-1, 4*om*om*P*P)
            mass = norm*sum(weights[i])
            assert abs(mass-1) < NODE
            e = norm*count[i]/2
            a = (norm*energy[i]+mass/om)/4
            out[key] = (e, (1+self.delta/2)*e, a, a-self.delta*e/2)
        return out

    def sample(self):
        for _ in range(58 if self.delta == F(3, 2) else 48):
            self.step(5)
        rows = [self.means()]
        for _ in range(GRID//5):
            self.step(GRID)
            rows.append(self.means())
        return rows


def certify(delta, rows, verbose=True):
    mid = rows[50]
    t_max = F(59 if delta == F(3, 2) else 49, 5)
    for om, phase in product((3, 8), ('A', 'B')):
        keys = [(om, phase, j) for j in (0, 1)]
        flip = delta == F(3, 2)
        sign = (1 if phase == 'A' else -1) if not flip else (
            -1 if om == 8 and phase == 'A' else 1)
        wsign = -1 if om == 8 and delta else 1
        diffs = [row[keys[1]][0]-row[keys[0]][0] for row in rows]
        work = [row[key][3] for row in rows for key in keys]
        em = min(sign*x for x in diffs)-2*PAD
        wm = min(wsign*x for x in work)-PAD
        assert em > F(63, 1000) and wm > F(56, 10000)
        hop = lattice.bounds(om, delta, t_max)
        assert em-hop['contrast_e'] > F(61, 1000)
        assert wm-hop['absolute_w'] > F(4, 1000)
        # Short ramps at fixed centers only.
        assert sign*diffs[50]-2*NODE > F(68, 1000)
        for key in keys:
            _, _, a, w = mid[key]
            if om == 8 and not flip:
                assert a+NODE < F(17, 1000) and wsign*w-NODE > F(1, 100)
            else:
                assert wsign*w-NODE > F(13, 100)
        if verbose:
            print(om, str(delta).rjust(3), phase, '%+.8f  %+.8f  %+.8f' %
                  (diffs[50], mid[keys[0]][3], mid[keys[1]][3]),
                  'interval |min| >', int(100000*em)/1e5, int(100000*wm)/1e5)
    if delta == F(1, 8):
        lo, hi = F(4, 1000), F(5, 1000)
        dl, dh = -F(39, 1000), -F(56, 10000)
        ah, bl = -F(35, 1000), -F(14, 1000)
        for row in rows:
            assert lo+PAD < row[8, 'one', 0][3] < hi-PAD
            for k, j in product(('A', 'B'), (0, 1)):
                assert dl+PAD < row[8, k, j][3] < dh-PAD
            assert row[8, 'A', 1][3] < ah-PAD and row[8, 'B', 1][3] > bl+PAD
        error = lattice.sharp_work(8, delta, t_max)
        assert error < F(46, 10000)
        for k, sign in [('A', -1), ('B', 1)]:
            dw = min(sign*(row[8, k, 1][3]-row[8, k, 0][3]) for row in rows)
            assert dw-2*PAD > F(52, 10000)
        lattice.check_crossing(lo, hi, dl, dh)
        lattice.check_split(lo, hi, ah, bl)


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    budget()
    print('Ω   δ   s   ΔE/4        W_off/4      W_on/4      absolute margins at J=0')
    result = {}
    for delta in (F(0), F(3, 2), F(1, 8)):
        rows = Family(delta).sample()
        certify(delta, rows)
        result[delta] = rows
    return result


if __name__ == '__main__':
    run()
