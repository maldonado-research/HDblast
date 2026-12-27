"""Stationary spherical thermal quadrature with coherent passive loading."""
from math import exp, sqrt
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import root
from scipy.special import roots_legendre, zeta

if not __debug__:
    raise SystemExit("Run with assertions enabled")

E, REF, N, I = 1.8, .10278215, 1300000, 24*zeta(5.)
A = np.hypot(1, E)
G = 3*A/E-E/A
S0 = (A-sqrt(A*A-8/E**2))/(2*E)
POLES = np.exp(1j*np.pi*(.5+(.5+np.arange(12))/12))


def mesh(edges, order):
    x, w = roots_legendre(order)
    edges = np.sort(edges)
    dz = np.diff(edges)[:, None]/2
    return (edges[:-1, None]+(1+x)*dz).ravel(), (w*dz).ravel()


def scatter(u, beta, reverse, rate=True):
    """Return S and dS/du on the positive real axis."""
    a = (1-beta)**(1/24)
    factors = 1j*u[:, None]-POLES
    ref = 1j*a*u[:, None]-POLES
    den = factors.prod(axis=1)
    num = ref.prod(axis=1)
    t = sqrt(beta)*u**12/den
    R, L = num/den, -num.conj()/den
    S = (L, t, R) if reverse else (R, t, L)
    if not rate:
        return S
    ld = (1j/factors).sum(axis=1)
    ln = (1j*a/ref).sum(axis=1)
    dt = t*(12/u-ld)
    dR, dL = R*(ln-ld), L*(ln.conj()-ld)
    return S, ((dL, dt, dR) if reverse else (dR, dt, dL))


def response(u, beta, reverse, gamma):
    """Fields for incident hot amplitude one. Differentiate only S."""
    (rh,t,rc), (dh,dt,dc) = scatter(u,beta,reverse)
    den = 1-gamma*rc
    b = t/den
    a = gamma*b
    y = rh+t*a
    thru = (1-gamma*gamma)*abs(b)**2
    stock = 1j*(y.conj()*(dh+dt*a)+b.conj()*(dt+dc*a))
    assert np.max(abs(thru+abs(y)**2-1))<3e-12
    assert np.max(abs(stock.imag))<2e-11 and np.min(stock.real)>-1e-11
    return thru, stock.real, abs(den), a


class Shell:
    def __init__(self, age, order, uncut):
        self.sigma = G/(8+(G/S0-8)*exp(G*(age-.05)))
        self.J = self.sigma*(G-8*self.sigma)
        self.f = 1.01*self.J/(800*(self.sigma/REF)**2.5)

        def deficit(v):
            q = 1e-8+self.f*(v+(v**(1/3)+1-(1-v)**(1/3))/8)
            z = q**(2/3)
            return z/(1+sqrt(1-z))
        self.d = quad(deficit,0,1,epsabs=1e-15,epsrel=1e-11)[0]
        self.Vstar = E*self.J*self.d/(6*(A-2*E*self.sigma))
        self.limit = 3*(self.Vstar-5e-6)/self.J
        self.uncut = uncut
        self.edge = (1.25*self.f+1e-8)**(1/3)
        self.wide = (2*self.f)**(1/3)
        v = self.f**(1/3)*np.array([0,.01,.05,.18,.4,.7,.9,1.,1.2,1.6,2.5,4])
        # Geometric intervals near the normal and the grazing endpoint.
        edges = np.r_[np.arcsin(np.r_[v,self.edge,self.wide]),.35,.6,1.,
                      np.pi/2-np.array([.25,.08,.025,.008,.002,0.])]
        angle, self.da = mesh(edges,order)
        self.sa = np.sin(angle)
        self.ca = np.cos(angle)
        self.D = self.sa**2/(1+self.ca)
        self.gamma = self.D/(1+self.ca)
        panels = [1.5,100,1500,9000,60000,260000,700000,N+.5]
        if uncut:
            panels.extend([3e6,6e6,12e6,25e6,50e6,1e8,2e8])
        self.nodes = mesh(panels,order)

    def weights(self, stock, discrete=False):
        theta = 1e6*sqrt((self.sigma-self.Vstar-2*stock*self.J/3)/REF)
        scale = 3*800*(theta/1e6)**5/((E*theta)**3*I*self.J)

        def block(n, dn):
            n = n[:,None]
            mu = np.sqrt(n*n-1)/E
            x = mu/(theta*self.sa)
            # x*g_0(x), with g_0 the thermal energy per mode in temperature units.
            w = n*n*dn[:,None]*x**2*np.exp(-x)/(-np.expm1(-x))
            return np.array([w.sum(axis=0), (w/mu).sum(axis=0)])
        if discrete:
            assert not self.uncut
            acc = np.zeros((2,self.sa.size))
            for first in range(2,N+1,2048):
                n = np.arange(first,min(N+1,first+2048),dtype=float)
                acc += block(n,np.ones_like(n))
        else:
            acc = block(*self.nodes)
        return acc*(scale*self.ca/self.sa*self.da)

    def evaluate(self, params, reverse, load=True, weights=None):
        ratio, beta, scaled = params
        r = (self.f*ratio)**(1/3)
        thru, cost, _, _ = response(r/self.sa,beta,reverse,self.gamma*load)
        gross, delayed = self.weights(scaled*1.e-4) if weights is None else weights
        spectrum = thru*gross
        power = spectrum.sum()
        deficit = spectrum@self.D/power
        stored = 1.e4*r*(cost@delayed)
        return np.array([power-1, deficit/self.d-1, stored-scaled,
                         spectrum[self.sa>self.edge].sum()/power,
                         spectrum[self.sa>self.wide].sum()/power])

    def fit(self, reverse, load=True):
        def objective(params):
            return self.evaluate(params,reverse,load)[:3]
        solved = root(objective,[1.18,.82,1.],tol=1.e-11)
        assert solved.success and np.max(abs(solved.fun))<2e-10
        x = solved.x
        assert 1.06<x[0]<1.40 and .68<x[1]<.95 and x[2]>0
        return np.r_[x,self.evaluate(x,reverse,load)[3:]]


def decay(u, beta, reverse, incident):
    """Free energy after both filter inputs are cut, in 1/omega_c units."""
    a = (1-beta)**(1/24)
    angles = np.arccos(np.longdouble(-1))*(.5+(.5+np.arange(12,dtype=np.longdouble))/12)
    p = np.exp(1j*angles)
    dp = np.prod(p[:,None]-p+np.eye(12),axis=1)
    t = sqrt(beta)*p**12/dp
    rh = np.prod(a*p[:,None]-p,axis=1)/dp
    rc = -np.prod(-a*p[:,None]-p,axis=1)/dp
    if reverse:
        rh, rc = rc, rh
    gram = -1/(p.conj()[:,None]+p)
    values = []
    for out, back in ((rh,t),(t,rc)):
        amp = (out+incident[:,None]*back)/(1j*u[:,None]-p)
        values.append(np.einsum('ij,jk,ik->i',amp.conj(),gram,amp))
    return values[0]+values[1]


def check_decay():
    worst = 0
    for reverse in (False,True):
        for beta in (.69,.817,.94):
            for r in (.038,.063):
                u = np.geomspace(r,40,320)
                velocity = np.sqrt(1-(r/u)**2)
                gamma = (1-velocity)/(1+velocity)
                _, stock, _, back = response(u,beta,reverse,gamma)
                residual = abs(decay(u,beta,reverse,back)-stock)
                worst = max(worst,np.max(residual))
    print('Largest dimensionless free-decay discrepancy',worst)
    # The Gram sum contains large cancelling residues. Long double can equal double.
    assert worst < (1e-7 if np.finfo(np.longdouble).eps<1e-17 else 5e-6)


def contrast(shell, fitted):
    x = fitted[:3]
    r = (x[0]*shell.f)**(1/3)
    flip = shell.evaluate(x,True)
    raw = shell.evaluate(x,False,False)
    vel = np.linspace(0,1,5001)[:-1]
    u = r/np.sqrt(1-vel**2)
    gamma = (1-vel)/(1+vel)
    den = [response(u,x[1],rev,gamma)[2].min() for rev in (False,True)]
    print('Power shift in ppm on reversal and on removing load, sampled denominator minima',
          *(f'{v:.9g}' for v in (1e6*flip[0],1e6*raw[0],*den)))
    assert flip[0]>1e-4 and raw[0]>0 and den[0]>.95 and den[1]>.018


if __name__=='__main__':
    check_decay()
    print("age uncut reversed Q/f beta stock_times_1e6 tail_old tail_2f limit_times_1e6")
    worst = 0
    for age in (.10001,.30,.52):
        for uncut in (False,True):
            low = Shell(age,12,uncut)
            high = Shell(age,24,uncut)
            for reverse in (False,True):
                raw = low.fit(reverse)
                fine = high.fit(reverse)
                print(age, int(uncut), int(reverse),
                      *(f"{v:.10g}" for v in fine*np.array([1,1,100,1,1])),
                      f"{high.limit*1e6:.9g}", flush=True)
                worst = max(worst,np.max(abs(fine-raw)))
                assert (fine[2]*1.e-4>high.limit)==(uncut and reverse)
                assert .073<fine[3]<.075 and .003<fine[4]<.004
                if not reverse:
                    contrast(high,fine)
                if age==.10001 and not uncut:
                    if not reverse:
                        # Compare the zero-load result to the old thermal routing fit.
                        unloaded = high.fit(False,False)
                        prior = [1.182544957,.8169026798,.08905095376,.07380374095,.003432209947]
                        assert np.max(abs(unloaded-prior))<1e-8
                    if '--discrete' in sys.argv:
                        w = low.weights(fine[2]*1.e-4,discrete=True)
                        check = low.evaluate(fine[:3],reverse,weights=w)
                        change = np.max(abs(check-np.r_[0.,0.,0.,fine[3:]]))
                        print('Exact degree sum, largest change',change,flush=True)
                        assert change<1e-7
    print('Largest absolute change on mesh doubling',worst)
    assert worst<1e-7
