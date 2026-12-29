"""Independent conditional radial propagation on the recorded shell histories."""
import csv
from math import pi
import os
from pathlib import Path
import sys

os.environ['OMP_NUM_THREADS'] = os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.sparse.linalg import LinearOperator, eigsh

ROOT = Path(__file__).resolve().parent
COUPLING = 10.
DURATION = .15


class Conditional:
    """Fixed sine grid for the pump, radial Fock axes for each full multiplet."""

    def __init__(self, N=95, L=5.25, levels=(12, 9, 9)):
        self.shape = (N, *levels)
        r = np.arange(1, N+1)
        self.y = (2*r/(N+1)-1)*L
        self.y2 = self.y**2
        self.k = (r*pi/(2*L))**2/2
        self.s = np.sin(np.outer(r, r)*pi/(N+1))*np.sqrt(2/(N+1))
        self.kin = (self.s*self.k)@self.s.T
        self.pot = (self.y2-1)/2
        self.data = []
        self.size = np.prod(self.shape)
        self.N = N
        for n, m in enumerate(levels, 1):
            f = np.sqrt(n*n+.21*COUPLING**2)
            j = np.arange(m)
            D = np.diag(2*j+n*n/2)
            up = np.diag(np.sqrt(j[1:]*(j[1:]-1+n*n/2)), -1)
            q2 = (D+up+up.T)/f
            p2 = f*(D-up-up.T)
            corr = 1j*(up-up.T)
            self.data.append((n, p2, q2, corr))
        self.static = list(self.local(COUPLING))
        self.dec = [np.linalg.eigh(a) for a in self.static]

    def local(self, g):
        for n, p2, q2, _ in self.data:
            w = np.sqrt(n*n+g*g*self.y2)[:, None, None]
            yield .5*(p2+w*w*q2-n*n*w*np.eye(len(q2)))

    def act(self, a, j, u):
        if j == 0:
            return (a@u.reshape(self.N, -1)).reshape(self.shape)
        t = np.moveaxis(u, j, 1)
        v = a@t.reshape(self.N, self.shape[j], -1)
        return np.moveaxis(v.reshape(t.shape), 1, j)

    def ground(self):
        pump = self.kin+np.diag(self.pot)

        def apply(v):
            u = v.reshape(self.shape)
            a = self.act(pump, 0, u)
            for j, m in enumerate(self.static, 1):
                a += self.act(m, j, u)
            return a.ravel()

        operator = LinearOperator((self.size, self.size), matvec=apply, dtype='d')
        start = np.zeros((self.N, self.size//self.N))
        start[:, 0] = np.exp(-self.y2)
        e, v = eigsh(operator, k=1, which='SA', tol=2e-10, v0=start.ravel())
        self.G = e[0]
        self.start = v[:, 0].reshape(self.shape)
        self.err = np.linalg.norm(apply(v[:, 0])-self.G*v[:, 0])
        assert self.err < 2.e-8
        return self

    def fields(self, u, g):
        weight = np.sum(abs(u.reshape(self.N, -1))**2, axis=1)
        for j, (n, p2, q2, corr) in enumerate(self.data, 1):
            d = n*n
            q = self.act(q2, j, u)
            density = (u.conj()*q).reshape(self.N, -1).sum(axis=1).real
            w = np.sqrt(d+g*g*self.y2)
            yield d, w, density, weight, j, p2, corr

    def measure(self, u, g):
        weight = np.sum(abs(u.reshape(self.N, -1))**2, axis=1)
        assert abs(weight.sum()-1) < 1.e-9
        K = np.vdot(u, self.act(self.kin, 0, u)).real+weight@self.pot
        chi = free = 0.
        moments = []
        for d, w, density, prob, j, p2, corr in self.fields(u, g):
            Q = density.sum()
            P = np.vdot(u, self.act(p2, j, u)).real
            C = np.vdot(u, self.act(corr, j, u)).real
            free += (P+d*Q-d*j*prob.sum())/2
            chi += (P+(w*w)@density-d*(w@prob))/2
            moments.append((Q/d, P/d, C/d))
        a = u.reshape(self.N, -1)
        purity = np.sum(abs(a@a.conj().T)**2)
        return K, chi, free, purity, np.array(moments)

    def work_terms(self, u, g, dg):
        bare = shift = weighted_count = 0.
        for d, w, density, weight, j, p2, _ in self.fields(u, g):
            momentum = (u.conj()*self.act(p2, j, u)).reshape(self.N, -1).sum(axis=1).real
            bare += g*dg*(self.y2@density)
            factor = -.5*g*dg*self.y2/w
            shift += factor@(d*weight)
            weighted_count += factor@((momentum+w*w*density)/(2*w)-d*weight/2)
        return bare, shift, weighted_count

    def sudden(self, u):
        # Integrate the same frequency weights with the state held fixed.
        bare = shift = weighted_count = 0.
        for d, w, density, weight, j, p2, _ in self.fields(u, COUPLING):
            momentum = (u.conj()*self.act(p2, j, u)).reshape(self.N, -1).sum(axis=1).real
            bare -= .5*COUPLING**2*(self.y2@density)
            shift += .5*d*((w-j)@weight)
            weighted_count += (np.log(w/j)@momentum+.5*(w*w-d)@density-d*(w-j)@weight)/4
        return bare, shift, weighted_count

    def radial_flow(self, u, dt, g, V):
        # Exact frozen-time evolution in the conditional Hamiltonian blocks.
        blocks = self.dec if g == COUPLING else map(np.linalg.eigh, self.local(g))
        for j, (e, v) in enumerate(blocks, 1):
            mat = (v*np.exp(-1j*dt*e)[:, None, :])@v.transpose(0, 2, 1)
            u = self.act(mat, j, u)
        phase = np.exp(-1j*dt*(self.pot+V))
        return phase[:, None, None, None]*u

    def advance(self, start, T, steps, drive=None):
        # Symmetric order-six composition of seven midpoint Strang steps.
        a = [.7845136104775573, .23557321335935813, -1.177679984178871]
        h = T/steps
        dt = h*np.array(a+[1-2*sum(a)]+a[::-1])
        mid = np.cumsum(dt)-dt/2
        kin = np.r_[dt[0]/2, (dt[1:]+dt[:-1])/2, dt[-1]/2]
        propagators = [(self.s*np.exp(-1j*t*self.k))@self.s.T for t in kin]
        u = start
        trace = expansion = 0.
        work = []

        def ramp(t):
            return (COUPLING*np.cos(pi*t/(2*T))**2,
                    -COUPLING*pi/(2*T)*np.sin(pi*t/T))

        for k in range(steps):
            t = k*h
            if drive is None:
                work.append(self.work_terms(u, *ramp(t)))
            for j, tm in enumerate(mid):
                u = self.act(propagators[j], 0, u)
                if drive is None:
                    g, V = ramp(t+tm)[0], 0.
                else:
                    g = COUPLING
                    V, wave, stretch = drive(t+tm, self.y)
                    p = np.sum(abs(u.reshape(self.N, -1))**2, axis=1)
                    trace += dt[j]*(p@wave)
                    expansion += dt[j]*(p@stretch)
                u = self.radial_flow(u, dt[j], g, V)
            u = self.act(propagators[-1], 0, u)
        if drive is not None:
            return u, (trace, expansion)
        work.append(self.work_terms(u, *ramp(T)))
        return u, simpson(work, dx=h, axis=0)


def reconstruct(samples, b):
    t, R, F = samples.T
    radius = CubicSpline(t, R)
    active = np.flatnonzero(F > 0)
    pieces = []
    for i in np.split(active, np.flatnonzero(np.diff(active) > 1)+1):
        assert len(i) >= 4 and i[0] > 0 and i[-1] < len(t)-1
        x = CubicSpline(t[i], np.cbrt(F[i]))
        left, right = t[i[0]-1], t[i[-1]+1]
        assert x(left) < 0 and x(right) < 0
        pieces.append((left, right, x))

    def drive(s, y):
        f = df = 0.
        for lo, hi, x in pieces:
            if lo <= s <= hi:
                X = max(x(s), 0.)
                f, df = X**3, 3*X**2*x(s, 1)
        r = radius(s)
        d = y-b*r
        return (.5*r*r*f*d*d, .5*r*r*df*d*d,
                radius(s, 1)*r*f*d*(y-2*b*r))
    return drive


def rows(name):
    with ROOT.joinpath(name+'.csv').open() as f:
        return list(csv.DictReader(f))


def run():
    fixed = {f'B10b{b}_three' for b in [0, 1]}
    launches = {r['run']:r for r in rows('results') if r['run'] in fixed}
    paths = rows('pulses')
    ref = {(r['run'],r['stage']):r for r in rows('release')}
    obs = {(r['run'],r['stage'],int(r['n'])):[
        float(r[k]) for k in ['Q','P','C']] for r in rows('moments')}
    assert set(launches) == fixed
    solver = Conditional().ground()
    records = []
    for steps in [96, 192]:
        for case in ['control', *sorted(fixed)]:
            control = case == 'control'
            key = 'B10b0_three' if control else case
            launch = launches[key]
            assert int(launch['N']) == 95 and float(launch['L']) == 5.25
            assert abs(float(launch['G'])-solver.G) < 1.e-8
            stage = 'ground' if control else 'pulse'
            pulse = np.array([[float(r[k]) for k in ['eta','R','F']]
                              for r in paths if r['run']==key])
            if control:
                v, (trace, stretch) = solver.start, (0.,0.)
            else:
                law = reconstruct(pulse, int(launch['b']))
                v, (trace, stretch) = solver.advance(solver.start, pulse[-1,0], steps, law)
            K, h, _, _, _ = solver.measure(v, COUPLING)
            H = K+h-solver.G
            def run_error(field):
                return 0 if control else float(launch[field])
            launch_error = max(abs(H-run_error('H')), abs(trace-run_error('Wtrace')),
                               abs(stretch-run_error('Wr')))
            for duration in [0, DURATION]:
                label = key+'_'+str(round(duration*1000))
                if duration:
                    u, (bare, shift, weighted_count) = solver.advance(v, duration, steps)
                else:
                    u, (bare, shift, weighted_count) = v, solver.sudden(v)
                k, h0, free, purity, moments = solver.measure(u, 0.)
                assert abs(free-h0) < 1.e-10
                work = bare+shift+solver.G
                defect = k+free-H-work
                assert shift > 0 and bare < 0
                deficit = (bare+shift)/shift
                count_floor = deficit**2/(4*(1-deficit))
                count = weighted_count/shift
                assert count >= count_floor-1.e-10
                expected = ref[label, stage]
                energy_error = max(abs(x-float(expected[field])) for field,x in
                                   [('K',k),('free',free),('W',work),('purity',purity)])
                saved = [obs[label,stage,n] for n in (1,2,3)]
                moment_error = np.max(abs(moments-saved))
                assert launch_error < (2.2e-4 if steps == 96 else 3.2e-5)
                assert energy_error < 2.6e-5 and moment_error < 4.e-6
                assert abs(defect) < (1.3e-6 if steps == 96 else 8.e-8)
                print(steps,label,stage,launch_error,energy_error,moment_error,
                      'work',bare,shift,'defects',H-trace-stretch,defect,flush=True)
                records.append(dict(run=label,stage=stage,steps=steps,G=solver.G,H=H,
                                    Wtrace=trace,Wr=stretch,K=k,free=free,purity=purity,
                                    bare=bare,shift=shift,W=work,deficit=deficit,
                                    count_floor=count_floor,count=count,
                                    launch_defect=H-trace-stretch,
                                    release_defect=defect,launch_error=launch_error,
                                    energy_error=energy_error,moment_error=moment_error))
    return records


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    out = run()
    path = ROOT/'alternate.csv'
    if '--write' in sys.argv:
        with path.open('w', newline='') as f:
            w = csv.DictWriter(f, out[0], lineterminator='\n')
            w.writeheader()
            w.writerows(out)
    for a, b in zip(out, rows('alternate'), strict=True):
        assert a.keys() == b.keys()
        for k, v in a.items():
            if isinstance(v, str):
                assert v == b[k]
            else:
                np.testing.assert_allclose(v,float(b[k]),atol=2.e-8,rtol=1.e-7)
    print('Verified independent radial propagation',len(out))
