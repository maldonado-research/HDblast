"""Outgoing pair spectra for the two inputs in the HDblast timing study.

The conditional law is computed by solving the regulated scattering equations.
Use build().tail(s) for a sharp threshold and build().average(fn) for smooth
responses. All output arrays have Source + before Source −.
"""
import argparse
import csv
from functools import cache
from math import pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_legendre


# All energies relative to d, the free parent energy minus P. The kinetic
# coordinate remains nonrelativistic. Only its incident velocity varies.
R, H, M = .42, .415, .84
Q, V, ETA, CUT = 8., sqrt(.9996), 1e-8, 4.
S_MIN, S_MAX = 1+R-H, 1+R+H   # minimum and maximum upper endpoint D
LOW, HIGH = sqrt(R-H), sqrt(R+H)
FREQ = Q*sqrt(2*M)
PREF = M*Q**2/(pi*H)
TARGETS = (0., 1., 1.005, 1.1, 1.101, 1.188, 1.2, 1.2785, 1.2795, 1.35,
           1.374, 1.42, 1.4845, 1.4855, 1.5, 1.6, 1.6905, 1.6915, 1.7,
           1.74, 1.7935, 1.82, 1.83)
FIELDS = 's plus minus minus_plus ratio incident_plus incident_minus'.split()


@cache
def gauss(n):
    if n < 2:
        raise ValueError("Use at least two Gauss nodes")
    x, w = roots_legendre(n)
    return (1+x)/2, w/2


def kernel_moment(a, b, z):
    """Integral of (a + b t²) exp(zt) on [0,1], including z=0."""
    small = abs(z) < .4
    u = np.where(small, 1, z)
    em = np.expm1(z)
    val = a*em/u + b*(np.exp(z)*u*(u-2)+2*em)/u**3
    t = z[small]
    v = np.full_like(t, a+b/3)
    power = 1.
    for j in range(1, 18):
        power = power*t/j
        v += power*(a/(j+1)+b/(j+3))
    val[small] = v
    return val


def spatial_grid(n):
    # At each node split the integral at the cusp |r-r'|=0. The third
    # index maps a polynomial in the original Gauss basis to each subgrid.
    r, w = gauss(n)
    inverse = (2*np.arange(n)+1)[:, None]*legvander(2*r-1,n-1).T*w
    t = np.column_stack([r[:, None]*r, r[:, None]+(1-r[:, None])*r])
    weights = np.column_stack([r[:, None]*w, (1-r[:, None])*w])
    interp = (legvander(2*t-1,n-1)@inverse)*weights[:, :, None]
    return r, w, abs(r[:, None]-t), interp


def wave(tau, grid):
    """Solve at kinetic energy tau². Return weighted profile times parent wave."""
    r, w, delta, interp = grid
    D = 1+tau*tau
    u = sqrt(2/M)*tau
    h = np.sin(pi*r)**2
    op, cl = sqrt(2*D/M), sqrt(2*(CUT-D)/M)

    def matrix(kernel):
        return np.einsum('ij,ijk->ik', kernel, interp)

    phase = Q*M
    parent = matrix(np.exp(1j*phase*u*delta))
    opened = op*kernel_moment(D+V, -D, 1j*phase*op*delta)
    closed = cl*kernel_moment(D+V, CUT-D, -phase*cl*delta)
    loop = matrix(opened-1j*closed)
    coupling = (ETA*M*Q**2/(2*pi*u))*h[:, None]*loop*h
    incident = np.exp(1j*phase*u*r)
    psi = np.linalg.solve(np.eye(len(r))+parent@coupling, incident)
    back = w*(coupling@psi)
    elastic = abs(1-incident.conj()@back)**2 + abs(incident@back)**2
    return w*h*psi, elastic


def powers(x):
    return x**3-x/3, x**5-5*x/33


class Projection:
    """Normalized outgoing laws. The constructor also fits the incoming pair."""

    def __init__(self, order, spatial):
        self.order = order
        grid = spatial_grid(spatial)
        self.r = grid[0]
        g, wg = gauss(order)
        tau = LOW+(HIGH-LOW)*g
        self.tau = tau
        # Barycentric weights at the incident Gauss nodes.
        self.bary = (-1.)**np.arange(order)*np.sqrt(g*(1-g)*wg)
        self.j, elastic = map(np.array, zip(*(wave(t,grid) for t in tau)))
        # At fixed tau, z is signed outgoing momentum divided by d sqrt(2m).
        D = 1+tau**2
        z = np.sqrt(D[:, None])*(2*g-1)
        S = D[:, None]-z**2
        f = self.intensity(self.j, z)*(S+V)
        n = 2*np.sqrt(D)*(f@wg)
        transfer = 2*np.sqrt(D)*((f*(S-1))@wg)
        self.flux_error = np.max(abs(elastic+ETA*(M*Q**2/(2*pi*tau))*n-1))
        # Integrals in dx, including the inverse incident speed, cancel tau.
        x = (tau**2-R)/H
        weights = PREF*wg*(HIGH-LOW)*(1-x*x)**2
        h3, h5 = powers(x)
        self.A = -(weights@transfer)/(weights@(transfer*x*x))
        self.C = (weights@(n*h3))/(weights@(n*h5))
        self.norm = 16/15+16*self.A/105
        p = self.packets(tau)*(PREF*wg*(HIGH-LOW))
        self.rate = ETA*(p@n)
        self.shift = ETA*(p@transfer)/self.rate  # conditional mean of S-1
        assert self.flux_error < 5e-13
        assert 28.28 < self.A < 28.33 and 1.1644 < self.C < 1.1646
        assert np.all(self.rate > 0)

    def packets(self, tau):
        x = (tau*tau-R)/H
        h3, h5 = powers(x)
        base, odd = 1+self.A*x*x, 20*(h3-self.C*h5)
        return np.stack([base+odd, base-odd])*((1-x*x)**2/self.norm)

    def interpolate(self, tau):
        distance = np.asarray(tau)[..., None]-self.tau
        same = distance == 0
        weights = self.bary/np.where(same, 1., distance)
        weights = np.where(same.any(axis=-1,keepdims=True), same, weights)
        return (weights/weights.sum(axis=-1,keepdims=True))@self.j

    def intensity(self, j, z):
        # j includes the integration weights over the spatial profile.
        phase = np.exp(-1j*FREQ*z[..., None]*self.r)
        return abs(np.einsum('...kn,...n->...k', phase, j))**2

    def coordinates(self, s):
        # lambda=log(tau+sqrt(1+tau²-s)). Then d tau = z_abs d lambda.
        g, w = gauss(self.order)
        k = np.asarray(s)[..., None]-1
        lo = np.sqrt(np.maximum(LOW**2,k))+np.sqrt(np.maximum(LOW**2-k,0.))
        hi = HIGH+np.sqrt(np.maximum(HIGH**2-k,0.))
        span = np.log(hi/lo)
        a = lo*np.exp(span*g)
        return .5*(a+k/a), .5*(a-k/a), w*span

    def density(self, s):
        """Conditional density per unit S, shape (2, *shape(s))."""
        s = np.asarray(s,dtype=float)
        if not np.isfinite(s).all():
            raise ValueError('finite S required')
        flat = s.ravel()
        out = np.zeros((2,len(flat)))
        active = np.flatnonzero((flat >= 0) & (flat < S_MAX))
        for start in range(0,len(active),128):
            use = active[start:start+128]
            tau, z, w = self.coordinates(flat[use])
            j = self.interpolate(tau)
            power = self.intensity(j,np.stack([z,-z],axis=-1)).sum(axis=-1)
            val = (self.packets(tau)*(w*power)).sum(axis=-1)
            out[:,use] = val*(flat[use]+V)*(ETA*PREF/2)/self.rate[:,None]
        return out.reshape((2,)+s.shape)

    def tail(self, s):
        """Conditional P(S>s) by integration inside the true restricted support."""
        s = float(s)
        if np.isnan(s):
            raise ValueError('invalid threshold')
        if s <= 0:
            return np.ones(2)
        if s >= S_MAX:
            return np.zeros(2)
        tau, vmax, w = self.coordinates(s)
        g, wg = gauss(self.order)
        z = vmax[:, None]*(2*g-1)
        S = 1+tau[:, None]**2-z*z
        flux = self.intensity(self.interpolate(tau),z)*(S+V)
        integral = self.packets(tau)@(2*w*vmax**2*(flux@wg))
        return ETA*PREF*integral/self.rate

    def rule(self, order=48, edges=()):
        """Return S values and conditional weights, shapes (n,) and (2,n).

        Pass thresholds or locations of rapidly changing responses in edges.
        Integrate each open interval separately. Nodes are in increasing order.
        """
        ends = sorted(set([0.,.93,S_MIN,1.045,1.2,S_MAX]+list(edges)))
        if not all(0 <= s <= S_MAX for s in ends):
            raise ValueError("edges must lie inside the outgoing support")
        z,w = gauss(order)
        nodes, weights = [], []
        for a,b in zip(ends,ends[1:]):
            # Resolve half powers near the right endpoint of each branch.
            end = S_MIN if b <= S_MIN else S_MAX
            lo,hi = sqrt(end-b),sqrt(end-a)
            t = lo+(hi-lo)*(1-z)
            nodes.append(end-t*t)
            weights.append(2*t*(hi-lo)*w)
        s = np.concatenate(nodes)
        prob = self.density(s)*np.concatenate(weights)
        return s,prob

    def average(self, fn, order=48, edges=()):
        """Average a vectorized smooth response fn(S), with S on the first axis."""
        s,p = self.rule(order,edges)
        value = np.asarray(fn(s))
        if not value.ndim:
            value = np.broadcast_to(value,s.shape)
        return np.tensordot(p,value,axes=(1,0))


def build(order=48, spatial=36):
    """Fit both packets. order controls energy and recoil, spatial the parent wave."""
    return Projection(order, spatial)


def tests(model, order):
    # Compare the moment match with the independent channel solver from the
    # timing study. Values below are reference checks, never fit inputs.
    np.testing.assert_allclose([model.A, model.C], [28.3067510873, 1.1644591292],
                               rtol=2e-9)
    np.testing.assert_allclose(model.rate/ETA, [6.522216128]*2, rtol=2e-9)
    np.testing.assert_allclose(model.shift*(1-V)*1.e9,
                               [3.386503409, -3.386503409], rtol=2e-7)
    s, w = model.rule(order, TARGETS)
    assert np.all(w >= 0) and np.all(np.diff(s) > 0)
    np.testing.assert_allclose(w.sum(axis=1), [1.,1.], rtol=0, atol=3e-12)
    np.testing.assert_allclose(w@(s-1), model.shift, rtol=0, atol=2e-12)
    rows = []
    for cut in TARGETS:
        a, b = model.tail(cut)
        np.testing.assert_allclose(w[:,s>cut].sum(axis=1), [a,b], rtol=2e-10)
        rows.append([cut,a,b,b-a,a/b,a*model.rate[0],b*model.rate[1]])
    # Frequency moments sample smooth complex-valued response functions.
    phi = model.average(lambda t: np.exp(1j*t[:,None]*np.arange(41)), order)
    return np.array(rows), phi


def main(write):
    a, phi = tests(build(36,28),36)
    fine = build()
    b, psi = tests(fine,48)
    np.testing.assert_allclose(a[:,1:3], b[:,1:3], rtol=2e-10)
    np.testing.assert_allclose(phi,psi,rtol=0,atol=3e-12)
    path = Path(__file__).with_name('projection.csv')
    if write:
        with path.open('w',newline='') as f:
            out = csv.writer(f,lineterminator='\n')
            out.writerow(FIELDS)
            out.writerows([[format(x,'.13g') for x in row] for row in b])
    with path.open() as f:
        reader = csv.reader(f)
        assert next(reader)==FIELDS
        np.testing.assert_allclose(np.array(list(reader),float), b, rtol=3e-8,atol=1e-24)
    print('Checked',len(b),'tail pairs. Largest absolute change on refinement',
          abs(b[:,1:3]-a[:,1:3]).max())
    print('A, C',fine.A,fine.C,'conditional ppb',fine.shift*(1-V)*1e9)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true',help='replace projection.csv')
    main(parser.parse_args().write)
