"""Finite gaps. Match the two spatial intervals before solving for chain site zero."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
from scipy.linalg import eigh, solve
from scipy.special import roots_legendre

M, L, DELTA, W = 20., 9.7, 1/8, 63/64
N = np.array([0., 1., 1., 2.])  # states 00 01 10 11
SWAP = np.eye(4)[[0, 2, 1, 3]]
XA = np.eye(4)[[2, 3, 0, 1]]


class Intervals:
    def __init__(self, E, n, m, height):
        self.E = E
        self.kin = np.sqrt(M*E)
        r = np.arange(n)
        right = np.sqrt((2*r+1)/L)
        low = np.minimum.outer(r, r)
        stiff = (2/L/M)*np.outer(right, right)*low*(low+1)
        stiff[(r[:, None]+r) % 2 != 0] = 0
        t, basis = eigh(stiff)
        d, rot = eigh(-XA-DELTA*np.diag(N))
        self.d = (t[:, None]+d).ravel()
        self.left = np.kron((right*(-1)**r)@basis, rot)
        self.right = np.kron(right@basis, rot)
        self.end = np.vstack((self.left, self.right))
        self.c = rot.T@(2*XA)@rot
        self.eye = np.eye(4*n)
        self.src = (-2j*self.kin/M)*self.left[0]
        self.g0 = self.local(E, direct=True)
        self.terms = []
        self.closed = np.zeros_like(self.g0[0])
        x, w = roots_legendre(m)
        u = (1+x)*np.pi/2
        k = u+1j*height*np.sin(u)
        dk = w*(np.pi/2)*(1+1j*height*np.cos(u))
        mu = dk*(2/np.pi)*np.sin(k)**2/(65+16*np.cos(k))
        assert abs(sum(mu)+W-1) < 1e-12
        for weight, z in zip(mu, E-65/8-2*np.cos(k)):
            g, data = self.local(z)
            self.closed += weight*g
            self.terms.append((weight, data))

    def local(self, z, direct=False):
        q = np.sqrt(M*(z+DELTA*N+0j))
        imp = np.tile(-1j*q/M, 2)
        if direct:
            a = (self.end.T*imp)@self.end
            a.flat[::len(a)+1] += self.d-z
            g = solve(a, self.eye, assume_a='sym')
        else:
            r = 1/(self.d-z)
            a = r[:, None]*self.end.T
            b = np.diag(1/imp)+self.end@a
            g = -a@(np.linalg.inv(b)@a.T)
            g.flat[::len(g)+1] += r
        trace = self.right@g
        incoming = trace.T*(-2j*q/M)
        reflection = self.right@incoming-np.eye(4)
        return g, (trace, incoming, reflection, q)

    @staticmethod
    def correction(data, sign, gap):
        trace, incoming, reflection, q = data
        phase = sign*np.exp(1j*q*gap)[:, None]*SWAP
        a = np.linalg.solve(np.eye(4)-phase@reflection, phase)
        return (incoming@a)@trace

    def side(self, sign, gap, closed_exchange):
        g, data = self.g0
        g = g+self.correction(data, sign, gap)
        gc = self.closed.copy()
        if closed_exchange:
            for w, data in self.terms:
                gc += w*self.correction(data, sign, gap)
        total = W*g+gc
        mat = (total.reshape(len(g), -1, 4)@self.c).reshape(g.shape)
        f = solve(self.eye+mat, np.sqrt(W)*(g@self.src), assume_a='gen')
        j = (f.reshape(-1, 4)@self.c).ravel()
        err = np.linalg.norm(f+total@j-np.sqrt(W)*(g@self.src))
        assert err < 1e-9
        left = self.left@(g@(self.src-np.sqrt(W)*j))
        loss = (M/self.kin)*np.vdot(j, gc@j).imag
        return left, loss

    def scatter(self, gap, closed_exchange=True):
        assert gap >= 0
        a, u = self.side(1, gap, closed_exchange)
        b, v = self.side(-1, gap, closed_exchange)
        refl, trans = (a+b)/2-np.eye(4)[0], SWAP@((a-b)/2)
        r, t = (abs(np.array([refl, trans]))**2)@np.sqrt(1+DELTA*N/self.E)
        p = (u+v)/2
        assert abs(r+t+p-1) < 1e-9 and min(r, t, p) > 0
        return np.array([r, t, p])


GAPS = (0., .05, .15, .25, .5, 1., 2., 5., 10., 20.)
GRIDS = ((78, 56, .63, 8), (90, 82, .80, 12), (98, 102, .48, 18))


def table(n, m, height, order):
    """R, T, P and P through ground exchanges only. Uniform in energy."""
    x, w = roots_legendre(order)
    samples = []
    for energy in 5+.001*x:
        pair = Intervals(energy, n, m, height)
        samples.append([np.r_[pair.scatter(d), pair.scatter(d, False)[2]] for d in GAPS])
    return np.einsum('i,ijk->jk', w/2, samples)


def main():
    rows = [table(*config) for config in GRIDS]
    out = rows[-1]
    print('gap R T P P_ground_exchange')
    for d, row in zip(GAPS, out, strict=True):
        print(d, *('%.13g' % v for v in row), flush=True)
    for config, values in zip(GRIDS[:-1], rows[:-1], strict=True):
        change = np.max(abs(values-out), axis=0)
        print(config, 'largest changes', change)
        assert np.max(change) < 1e-11
        if config == GRIDS[1]:
            assert np.max(change) < 1e-12
    assert max(abs(out[:, :3].sum(axis=1)-1)) < 1e-10
    assert 160 < out[0, 2]/out[0, 3] < 165
    assert out[2, 2] > out[1, 2] and out[5, 2] < out[5, 3]
    assert max(abs(out[-3:, 2]-out[-3:, 3])) < 1e-13
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
