"""Packet energy partition in an autonomous slab. Use a single BLAS thread."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.linalg import eigh, solve
from scipy.optimize import brentq
from scipy.special import roots_legendre

M, L, DELTA = 20., 9.7, 1/8
W, CENTER, EDGE = 63/64, 65/8, 49/8
Q = np.array([0., 2., 1., 1., 2.])
SETTINGS = {'A-off': (.75, 0), 'A-on': (.75, 1),
            'B-off': (.25, 0), 'B-on': (.25, 1)}


def chain(z):
    """Continuum part of the site-zero transform, boundary from Im z > 0."""
    a = CENTER-z
    lead = (a - np.sqrt(a*a-4+0j).conjugate())/2  # a > 0 here
    return 1/(1/8-z-lead) + W/z


class Block:
    """One parity. Diagonal bulk, rank-five endpoint, normalized pole residues."""

    def __init__(self, s, ell, parity, n, m, arc):
        self.sign = (-1)**parity
        degrees = np.arange(parity, n, 2)
        right = np.sqrt((2*degrees+1)/L)
        low = np.minimum.outer(degrees, degrees)
        stiff = (2/L/M)*np.outer(right, right)*low*(low+1)
        c = np.zeros((5, 5))
        c[2:4, :2] = np.sqrt(2)*np.array([[1, s], [0, np.sqrt(1-s*s)]])
        c += c.T.copy()
        v = -c.copy()
        v[1, 4] = v[4, 1] = ell
        t, rot = eigh(stiff)
        d, o = eigh(v-DELTA*np.diag(Q))
        self.bulk = (t[:, None]+d).ravel()
        self.end = np.kron(right @ rot, o)
        self.u = np.sqrt(2)*self.end.T
        self.c = o.T @ (2*c) @ o
        self.eye = np.eye(len(self.bulk))
        self.poles(t, o, v)
        x, dx = roots_legendre(m)
        u = (1+x)*(np.pi/2)
        k = u+1j*arc*np.sin(u)
        dk = dx*(np.pi/2)*(1+1j*arc*np.cos(u))
        self.lam = CENTER+2*np.cos(k)
        self.mu = dk*(2/np.pi)*np.sin(k)**2/(65+16*np.cos(k))
        assert abs(self.mu.sum()+W-1) < 2e-12

    def poles(self, t, o, v):
        def matrix(b):
            surface = np.sqrt((-DELTA*Q-b)/M)
            h = (self.u*surface)@self.u.T
            h.flat[::len(h)+1] += self.bulk-b
            return h

        lo, hi = -5.15, -1.10
        assert self.bulk.min() > lo
        last = np.linalg.eigvalsh(matrix(hi))
        levels, columns = [], []
        for i in np.flatnonzero(last < 0):
            def eigen(b):
                return eigh(matrix(b), subset_by_index=[i, i], eigvals_only=True)[0]
            b = brentq(eigen, lo, hi, xtol=2e-13)
            y = eigh(matrix(b), subset_by_index=[i, i])[1][:, 0]
            assert np.linalg.norm(matrix(b) @ y) < 2e-9
            levels.append(b)
            columns.append(y)
        self.beta = np.array(levels)
        y = np.array(columns).T
        decay = np.sqrt(M*(-DELTA*Q[:, None]-self.beta))
        edge = self.end @ y
        y /= np.sqrt(1+(edge**2/decay).sum(axis=0))
        self.y = y
        edge = self.end @ y
        outside = 2*edge[:, :, None]*edge[:, None, :]/(decay[:, :, None]+decay[:, None, :])
        assert np.max(abs(y.T@y+outside.sum(axis=0)-np.eye(len(levels)))) < 2e-9
        inside = np.einsum('ac,rci->rai', o, y.reshape(-1, 5, len(levels)))
        self.T = (y.T*np.repeat(t, 5))@y + (
            outside*decay[:, :, None]*decay[:, None, :]).sum(axis=0)/M
        self.N = np.einsum('rai,a,raj->ij', inside, Q, inside)+np.einsum('a,aij->ij', Q, outside)
        self.V = np.einsum('rai,ab,rbj->ij', inside, v, inside)
        assert np.max(abs(self.T-DELTA*self.N+self.V-np.diag(self.beta))) < 2e-9

    def green(self, z):
        # Transpose, not complex conjugate. The resolvent is complex symmetric.
        r = 1/(self.bulk-z+0j)
        a = r[:, None]*self.u
        b = self.u.T@a
        b.flat[::6] += 1j/np.sqrt((z+DELTA*Q+0j)/M)
        out = -a @ (np.linalg.inv(b) @ a.T)
        out.flat[::len(r)+1] += r
        return out

    def scatter(self, E):
        kin = np.sqrt(M*E)
        # Direct inversion at the incident energy avoids cancellation at a
        # Neumann eigenvalue of the isolated interval.
        a = (self.u*(-1j*np.sqrt((E+DELTA*Q)/M)))@self.u.T
        a.flat[::len(a)+1] += self.bulk-E
        g0 = solve(a, self.eye, assume_a="sym")
        gc = np.zeros_like(g0)
        for w, lam in zip(self.mu, self.lam):
            gc += w*self.green(E-lam)
        # Replace the contour integral of each low pole by its exact transform.
        z = E-self.beta
        diff = chain(z) - (self.mu[:, None]/(self.lam[:, None]-z)).sum(axis=0)
        gc += (self.y*diff)@self.y.T
        src = (-2j*kin/M)*self.sign*self.end[0]
        g = W*g0+gc
        gc2 = (g.reshape(len(g), -1, 5) @ self.c).reshape(g.shape)
        f = solve(self.eye+gc2, np.sqrt(W)*(g0@src), assume_a='gen')
        j = (f.reshape(-1, 5) @ self.c).ravel()
        assert np.linalg.norm(f+g@j-np.sqrt(W)*(g0@src)) < 1e-9
        right = self.end @ (g0@(src-np.sqrt(W)*j))
        amp = np.sqrt(M/kin)*(self.y.T@j)
        opt = (M/kin)*np.vdot(j, gc@j).imag
        return np.array([self.sign*right, right]), amp, opt


def density(z):
    return np.sqrt(np.maximum(0., 1-((z-CENTER)/2)**2))/(8*z)


class Slab:
    def __init__(self, setting, n=88, m=24, arc=.65):
        self.blocks = [Block(*SETTINGS[setting], p, n, m, arc) for p in (0, 1)]
        self.beta = np.concatenate([b.beta for b in self.blocks])
        self.expect = np.hstack([np.array([b.T.diagonal(), b.N.diagonal(), b.V.diagonal()])
                                 for b in self.blocks])
        self.parity = np.concatenate([np.full(len(b.beta), p) for p, b in enumerate(self.blocks)])
        self.openings = sorted(x for x in EDGE+self.beta if 4.98 < x < 5.02)
        self.errors = np.zeros(3)

    def amplitudes(self, E):
        rays, amps, optical = zip(*(block.scatter(E) for block in self.blocks))
        rays = sum(rays)
        rays[0, 0] -= 1
        prob = np.sqrt(1+DELTA*Q/E)*abs(rays)**2
        amp = np.concatenate(amps)
        weight = density(E-self.beta)*abs(amp)**2
        free = prob.sum(axis=0)
        tf = (E+DELTA*Q)@free
        nf = Q@free
        t, n, v = self.expect@weight
        h = (E-self.beta)@weight
        err = [abs(1-free.sum()-weight.sum()), abs(sum(optical)-weight.sum()),
               abs(tf+t+h+v-DELTA*(nf+n)-E)]
        self.errors = np.maximum(self.errors, err)
        return np.array([*prob.sum(axis=1), weight.sum(), tf, nf, t, n, v, h]), amp


COLUMNS = ['R', 'F', 'P', 'T_free', 'N_free', 'T_loc', 'N_loc', 'V', 'h']
WINDOWS = {'narrow': .001, 'broad': .02}


def nodes(a, b, splits, order):
    """Change variables to flatten square roots at *both* ends of a panel."""
    x, w = roots_legendre(order)
    u = (1+x)*(np.pi/2)
    points = [a]+sorted(set(j for j in splits if a < j < b))+[b]
    for l, r in zip(points, points[1:]):
        for v, dv in zip((1-np.cos(u))/2, w*np.sin(u)*(np.pi/4)):
            yield l+(r-l)*v, (r-l)*dv


def means(slab, order):
    out = {'stationary': slab.amplitudes(5.)[0]}
    for name, d in WINDOWS.items():
        out[name] = sum(w*slab.amplitudes(e)[0] for e, w in
                        nodes(5-d, 5+d, slab.openings, order))/(2*d)
    return out


def beats(slab, order):
    """Add Re[coefficient * exp(-i gap t)] for each pair. Flat incident phase."""
    d = WINDOWS['broad']
    rows = []
    offset = 0
    for b in slab.blocks:
        for j, bj in enumerate(b.beta):
            for i, bi in enumerate(b.beta[:j]):
                gap = bj-bi
                assert gap > 2*WINDOWS['narrow']
                lower, upper = max(5-d, EDGE+bi), 5+d-gap
                if lower >= upper:
                    continue
                split = slab.openings+[a-gap for a in slab.openings]
                coef = 0j
                for e, w in nodes(lower, upper, split, order):
                    ai = slab.amplitudes(e)[1][i+offset]
                    aj = slab.amplitudes(e+gap)[1][j+offset]
                    coef += w*density(e-bi)*ai.conjugate()*aj/d
                T, N, V = coef*np.array([b.T[i, j], b.N[i, j], b.V[i, j]])
                assert abs(T-DELTA*N+V) < 1e-12
                rows.append([gap, T.real, T.imag, N.real, N.imag, V.real, V.imag])
        offset += len(b.beta)
    return np.array(sorted(rows))


def evaluate(setting, n=98, m=52, arc=.68, order=24):
    slab = Slab(setting, n, m, arc)
    out = means(slab, order)
    oscillations = beats(slab, order)
    return slab, out, oscillations


def tables(results):
    ledger = ['setting,packet,'+','.join(COLUMNS)]
    pairs = ['setting,gap,T_re,T_im,N_re,N_im,V_re,V_im']
    for setting, (slab, out, oscillations) in results.items():
        for name, row in out.items():
            ledger.append(','.join([setting, name]+[f'{v:.13g}' for v in row]))
        for row in oscillations:
            pairs.append(','.join([setting]+[f'{v:.13g}' for v in row]))
    return '\n'.join(ledger)+'\n', '\n'.join(pairs)+'\n'


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    results = {}
    for setting in SETTINGS:
        results[setting] = evaluate(setting)
        slab, out, oscillations = results[setting]
        print(setting, slab.openings, slab.errors, len(oscillations), flush=True)
        assert np.max(slab.errors) < 5e-9
    print(*tables(results), sep='\n')
