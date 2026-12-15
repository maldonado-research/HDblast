"""Phase average for separated one-donor slabs with a shared chain."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from scipy.linalg import eigh, solve
from scipy.optimize import brentq
from scipy.special import roots_legendre

M, L, DELTA = 20., 9.7, 1/8
W, CENTER, EDGE = 63/64, 65/8, 49/8
Q = np.array([0., 1.])
H = np.array([1., 0., 0., 0.])
I4 = np.eye(4)
HALF = .001


def chain(z):
    """Continuum transform for the endpoint, with the ground atom removed."""
    a = CENTER-z
    lead = (a-np.sqrt(a*a-4+0j).conjugate())/2
    return 1/(1/8-z-lead) + W/z


class Parity:
    """Single-donor Legendre form, with all incident occupations at once."""

    def __init__(self, parity, n, m, arc):
        self.sign = (-1)**parity
        degrees = np.arange(parity, n, 2)
        right = np.sqrt((2*degrees+1)/L)
        low = np.minimum.outer(degrees, degrees)
        stiff = (2/L/M)*np.outer(right, right)*low*(low+1)
        local = np.array([[0., -1.], [-1., -DELTA]])
        self.h = np.kron(stiff, np.eye(2))+np.kron(np.eye(len(degrees)), local)
        self.end = np.kron(right, np.eye(2))
        self.eye = np.eye(len(self.h))
        self.flip = np.arange(len(self.h)) ^ 1
        self.scale = np.repeat(1/np.sqrt(1+np.diag(stiff)), 2)
        self.poles()
        x, dx = roots_legendre(m)
        u = (1+x)*(np.pi/2)
        k = u+1j*arc*np.sin(u)
        dk = dx*(np.pi/2)*(1+1j*arc*np.cos(u))
        self.lam = CENTER+2*np.cos(k)
        self.mu = dk*(2/np.pi)*np.sin(k)**2/(65+16*np.cos(k))
        assert abs(self.mu.sum()+W-1) < 2e-12

    def form(self, z):
        # Both faces contribute the same quadratic form within one parity.
        surface = -1j*np.sqrt((z+DELTA*Q+0j)/M)
        a = self.h+2*(self.end.T*surface)@self.end
        a.flat[::len(a)+1] -= z
        return (a*self.scale)*self.scale[:, None]

    def poles(self):
        lo, hi = -5.2, -.90
        assert np.linalg.eigvalsh(self.form(lo).real)[0] > 0
        last = np.linalg.eigvalsh(self.form(hi).real)
        levels, columns = [], []
        for i in np.flatnonzero(last < 0):
            def eigen(b):
                return eigh(self.form(b).real, subset_by_index=[i, i],
                            eigvals_only=True)[0]
            b = brentq(eigen, lo, hi, xtol=5e-15)
            y = eigh(self.form(b).real, subset_by_index=[i, i])[1][:, 0]
            assert np.linalg.norm(self.form(b) @ y) < 2e-9
            levels.append(b)
            columns.append(y)
        self.beta = np.array(levels)
        y = np.column_stack(columns)*self.scale[:, None]
        decay = np.sqrt(M*(-DELTA*Q[:, None]-self.beta))
        y /= np.sqrt((y**2).sum(axis=0)+((self.end @ y)**2/decay).sum(axis=0))
        self.y = y

    def green(self, z):
        r = solve(self.form(z), self.eye, assume_a='sym')
        return (r*self.scale)*self.scale[:, None]

    def scatter(self, energy):
        k = np.sqrt(M*(energy+DELTA*Q))
        g0 = self.green(energy)
        gc = np.zeros_like(g0)
        for w, lam in zip(self.mu, self.lam):
            gc += w*self.green(energy-lam)
        # Integrate the known low poles exactly, keeping the smooth remainder.
        z = energy-self.beta
        diff = chain(z)-(self.mu[:, None]/(self.lam[:, None]-z)).sum(axis=0)
        gc += (self.y*diff) @ self.y.T
        src = self.sign*self.end.T*(-2j*np.sqrt(k)/M)
        g = W*g0+gc
        f = solve(self.eye+2*g[:, self.flip], np.sqrt(W)*(g0 @ src),
                  assume_a='gen')
        j = 2*f[self.flip]
        right = self.end @ (g0 @ (src-np.sqrt(W)*j))
        scattering = 2*self.sign*np.sqrt(k)[:, None]*right-np.eye(2)
        density = np.sqrt(np.maximum(0., 1-((z-CENTER)/2)**2))/(8*z)
        amp = -1j*np.sqrt(M*density)[:, None]*(self.y.T @ j)
        defect = np.eye(2)-scattering.conj().T @ scattering-2*amp.conj().T @ amp
        error = max(abs(scattering-scattering.T).max(), abs(defect).max())
        return scattering, amp, error


class One:
    """One slab, two occupation channels, normalized to probability current."""

    def __init__(self, n=98, m=52, arc=.68):
        self.blocks = [Parity(p, n, m, arc) for p in (0, 1)]
        self.beta = np.concatenate([b.beta for b in self.blocks])
        self.sign = np.concatenate([np.full(len(b.beta), b.sign) for b in self.blocks])
        self.errors = 0.
        self.grid_error = np.zeros(2)
        self.balance = 0.
        self.reflect = 0.

    def scatter(self, e):
        """Return reflection and transmission for either incident side."""
        return self.channels(e)[:2]

    def channels(self, e):
        """Also return the guided map for incidence from the left."""
        even, odd = [b.scatter(e) for b in self.blocks]
        self.errors = max(self.errors, even[2], odd[2])
        r, t = (even[0]+odd[0])/2, (even[0]-odd[0])/2
        self.reflect = max(self.reflect, np.linalg.norm(r, 2))
        return r, t, np.vstack((even[1], odd[1]))


def pair(one, E, with_guides=False):
    """Embed the two spectator sectors. Order the bits as 00, 01, 10, 11."""
    ra, ta, rb, tb = [np.zeros((4, 4), complex) for _ in range(4)]
    for b in range(2):
        r, t, amp = one.channels(E+DELTA*b)
        assert np.count_nonzero(E+DELTA*b-one.beta > EDGE) == 3*b
        ia = np.ix_([b, b+2], [b, b+2])
        ib = np.ix_([2*b, 2*b+1], [2*b, 2*b+1])
        ra[ia], ta[ia] = r, t
        rb[ib], tb[ib] = r, t
    blocks = ra, ta, rb, tb
    if not with_guides:
        return blocks
    # Only spectator one is open. No incident-left component drives A's guides.
    ga = np.zeros((len(amp), 4), complex)
    gb = np.zeros_like(ga)
    ga[:, [1, 3]] = one.sign[:, None]*amp  # Incidence from the right.
    gb[:, [2, 3]] = amp
    return blocks, (ga, gb)


def norm2(q):
    return np.vdot(q, q).real


def phases(blocks, guided):
    """Integrate the torus by summing the squared Fourier coefficients."""
    ra, ta, rb, tb = blocks
    ga, gb = guided
    reflected, transmitted = norm2(ra @ H), 0.
    pa, pb = 0., 0.
    wave = (ta @ H).reshape(4, 1, 1)
    # A separate iteration discards phases after each gap traversal.
    a, b, start = abs(ra)**2, abs(rb)**2, abs(ta @ H)**2
    la, lb = [(abs(g)**2).sum(axis=0) for g in guided]
    populations = start
    correction = 0.
    for j in range(1, 50):
        # Store powers of z0 and z2. The z1 power fills out total degree j.
        q = np.zeros((4, j+1, j+1), complex)
        q[0, 1:, :-1] = wave[0]
        q[1:3, :-1, :-1] = wave[1:3]
        q[3, :-1, 1:] = wave[3]
        q = q.reshape(4, -1)
        if j % 2:
            transmitted += norm2(tb @ q)
            coherent, classical = norm2(gb @ q), lb @ populations
            pb += coherent
            wave = rb @ q
            populations = b @ populations
        else:
            reflected += norm2(ta @ q)
            coherent, classical = norm2(ga @ q), la @ populations
            pa += coherent
            wave = ra @ q
            populations = a @ populations
        if j <= 3:
            assert abs(coherent-classical) < 1e-21
        else:
            correction += coherent-classical
        if j == 2:
            second = coherent
        if j == 4:
            fourth, fourth_classical = coherent, classical
        if j >= 4 and max(norm2(wave), populations.sum()) < 1e-28:
            break
        wave = wave.reshape(4, j+1, j+1)
    else:
        raise RuntimeError('Reflection series too long')
    missing = 1-reflected-transmitted
    assert abs(missing-pa-pb) < 1e-10
    arrivals = np.linalg.solve(I4-a @ b, start)
    incoherent = lb @ arrivals + la @ (b @ arrivals)
    first = start[2]*lb[2]
    assert abs(pa+pb-incoherent-correction) < 1e-21
    return dict(R=reflected, T=transmitted, P=pa+pb, first=first,
                incoherent=incoherent, P_A=pa, P_B=pb, deficit=missing,
                second=second, fourth=fourth, fourth_incoherent=fourth_classical,
                correction=correction)


def direct(blocks, guided, order=16):
    """Batched gap matching on an equally spaced three-angle grid."""
    ra, ta, rb, tb = blocks
    z = np.exp(2j*np.pi*np.arange(order)/order)
    theta = np.array(np.meshgrid(z, z, z, indexing='ij')).reshape(3, -1)
    phase = theta[[0, 1, 1, 2]].T
    back = phase[:, :, None]*rb*phase[:, None, :]
    incident = np.broadcast_to((ta @ H)[:, None], (len(phase), 4, 1))
    u = np.linalg.solve(I4-ra @ back, incident)
    r = (ra @ H)[:, None]+ta @ (back @ u)
    t = tb @ (phase[:, :, None]*u)
    ga, gb = guided
    rays = r, t, ga @ (back @ u), gb @ (phase[:, :, None]*u)
    prob = np.array([(abs(ray)**2).sum(axis=(1, 2)) for ray in rays])
    assert max(abs(prob.sum(axis=0)-1)) < 1e-10
    return prob.mean(axis=1)


def mean(one, order=16, grid=16):
    """Integrate the flat probability density over [4.999, 5.001]."""
    x, w = roots_legendre(order)
    out = {}
    for e, wt in zip(5+HALF*x, w/2):
        blocks, guided = pair(one, e, True)
        row = phases(blocks, guided)
        one.balance = max(one.balance, abs(row['P']-row['deficit']))
        if grid:
            ref = [row[q] for q in ('R', 'T', 'P_A', 'P_B')]
            error = abs(direct(blocks, guided, grid)-ref)
            one.grid_error = np.maximum(one.grid_error, [max(error[:2]), max(error[2:])])
        for k, y in row.items():
            out[k] = out.get(k, 0.) + wt*y
    return out


def main():
    results = []
    print('n m arc order grid P first incoherent correction deficit')
    for n, m, arc, order, grid in ((88, 40, .78, 8, 14),
                                    (98, 52, .68, 16, 16),
                                    (112, 64, .57, 20, 18)):
        one = One(n, m, arc)
        row = mean(one, order, grid)
        results.append(row)
        print(n, m, arc, order, grid, *('%.13g' % row[k] for k in
              ('P', 'first', 'incoherent', 'correction', 'deficit')), flush=True)
        print('  parity %.3g, balance %.3g, max reflection norm %.6g' %
              (one.errors, one.balance, one.reflect))
        print('  angular difference for free %.3g, guided %.3g' % tuple(one.grid_error))
        assert one.reflect < .11 and max(one.errors, one.balance) < 1e-10
        assert one.grid_error[0] < 1e-11 and one.grid_error[1] < 1e-20
        assert 1.07 < row['P']/row['first'] < 1.09
        assert 4e-18 < row['correction'] < 5e-18
    for key in ('P', 'first', 'P_A', 'P_B', 'incoherent', 'correction'):
        assert max(abs(x[key]-row[key]) for x in results) < 1e-17
    print('Single-slab low levels', *('%.11f' % b for b in sorted(one.beta)))
    print('Last packet average')
    for key, value in row.items():
        print(' ', key, '%.13g' % value)
    return row


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
