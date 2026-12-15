"""Independent Volterra calculation for the vacuum histories."""
import csv
import itertools
import subprocess
import tempfile
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

HERE = Path(__file__).resolve().parent
G = 5.1e-7
B = (4/7) * 10.75 * (10.75/106.75)**(1/3)
RATES = (1e-10, 1e-8, 1e-6, 1e-4)


def seed(start):
    source = HERE.parent / 'HDBLAST_SEQUENCE_20261215' / 'late.csv'
    with source.open() as f:
        (r,) = [r for r in csv.DictReader(f) if
                (r['case'], r['stretch'], r['start'], r['model'], r['q0']) ==
                ('0-16384', '1', str(start), 'sweep', '0.333333333333')]
    return float(r['beta']), start**2*float(r['hidden_start'])


def panel(h, count):
    # Matrix integrating an interpolating polynomial to each interior node.
    x, w = leggauss(count)
    p = legvander(x, count)
    u = p[:, 1:].copy()
    u[:, 0] += 1
    u[:, 1:] -= p[:, :-2]
    A = (h/4) * (u @ p[:, :-1].T) * w
    return (1+x)*h/2, w*h/2, A


def compute(eta, start, mu, steps, order):
    beta, W = seed(start)
    K = np.sqrt(1 - 4 * mu**2)
    C = eta * mu**2 / G
    temp = (90*160*beta/(106.75*24*np.pi**4))**.25 / mu
    x, w, A = panel(1/steps, order)
    J, V = start**2-W, 0.
    a_old, N = np.zeros(0), np.zeros(0)
    last = J
    residual = 0.
    values = [[1., 0., 0., 0., B*W/J, start, J]]
    for j in range(14*steps):
        a = np.exp(j/steps + x)
        af = np.exp((j+1)/steps)
        # Each existing weight is a comoving count. The only new times are
        # quadrature nodes in this panel, until the negligible source cut.
        active = J > 0.
        emitted = np.r_[a_old, a] if active else a_old
        E = np.hypot(mu, (.5*K)*emitted/a[:, None])
        Ef = np.hypot(mu, (.5*K)*emitted/af)
        q = np.sqrt(last+W)/a**2
        logratio = np.zeros(order)
        for _ in range(32):
            # Cumulative proper-time optical depth relative to the panel start.
            k = C/q
            rate = k[:, None]/E
            depth = A @ rate
            if active:
                L = J*np.exp(logratio)
                tau = beta*L/(K*K*a**3*q)
                alpha = K*(-np.expm1(-tau)/tau)/q
                next_log = -A @ alpha
                # Undo pre-birth optical depth for this panel's new packets.
                source = 2*L*alpha*np.exp(np.diag(depth[:, -order:]))
                packets = np.column_stack((N*np.exp(-depth[:, :-order]),
                                           A*source*np.exp(-depth[:, -order:])))
            else:
                L = np.zeros(order)
                next_log = logratio
                packets = N*np.exp(-depth)
            heat = k*a*packets.sum(axis=1)
            Y = a*(L + (E*packets).sum(axis=1)) + V + A @ heat
            next_q = np.sqrt(Y+W)/a**2
            err = max(np.max(abs(next_q/q-1)), np.max(abs(next_log-logratio)))
            q, logratio = next_q, next_log
            if err < 2e-13:
                break
        else:
            raise ArithmeticError('Volterra iteration failed')

        if active:
            N = np.r_[N, w*source]
            J *= np.exp(-w @ alpha)
        N *= np.exp(-w @ rate)
        V += w @ heat
        D = af * (Ef @ N)
        S = af * J
        total = S + D + V
        trace = a*(L + mu**2*(packets/E).sum(axis=1))
        residual = max(residual, abs(total-last-w@trace)/total)
        last, a_old = total, emitted
        if (j+1) % (steps//8) == 0:
            values.append([S/total, D/total, V/total, temp*V**.25/af, B*W/total,
                           np.sqrt(total+W)/af**2, total])
        if 0 < J < 1e-50:
            J = 0.
    if J > 0:
        raise ArithmeticError('late source cut')
    return np.array(values), residual


def solve_all():
    for start, mu in ((20,.01),(50,.01),(100,.01),(20,.00995),(20,.01005)):
        for eta in RATES:
            coarse, r = compute(eta, start, mu, 8, 8)
            fine, s = compute(eta, start, mu, 16, 10)
            diff = abs(coarse-fine)
            diff[:,4:] /= fine[:,4:]
            if not (r <= 1e-11 and s <= 1e-11 and np.max(diff) <= 1e-10):
                raise ArithmeticError('Volterra refinement or stress')
            yield (start, mu, eta), fine


def compare(d):
    with (HERE/'history.csv').open() as f:
        rows = [r for r in csv.DictReader(f) if r['channel']=='vacuum']
    errors = []
    for eta in RATES:
        data = [[float(r[c]) for c in ('n','field','gas','visible','temp','excess')]
                for r in rows if float(r['eta'])==eta]
        if not np.array_equal(np.arange(97)/8, np.array(data)[:,0]):
            raise ValueError('missing history')
        ref = d[20,.01,eta][:97,:5]
        dif = abs(ref - np.array(data)[:,1:])
        dif[1:,3] /= ref[1:,3]
        dif[:,4] /= ref[:,4]
        errors.append(dif.max(axis=0))
    err = np.max(errors,axis=0)
    print('History changes, absolute shares then relative temperature and excess',err)
    if not np.all(err<=2e-5):
        raise ArithmeticError('vacuum histories')
    with (HERE/'runs.csv').open() as f:
        runs = [r for r in csv.DictReader(f) if r['channel']=='vacuum']
    if len(runs)!=32:
        raise ValueError('missing vacuum runs')
    errors = []
    for r in runs:
        sol = d[int(r['start']),float(r['mu']),float(r['eta'])]
        vis = sol[:,2]
        def cross(x):
            j = np.flatnonzero(vis<x)[-1]
            return (j+(x-vis[j])/(vis[j+1]-vis[j]))/8
        end = sol[-1,[4,6,5,3]]
        points = np.r_[cross(.5),cross(.99),vis[[32,64,96]],end]
        cols = ('n50','n99','visible4','visible8','visible12',
                'excess','comoving','q_end','temp_end')
        delta = abs(points - [float(r[k]) for k in cols])
        delta[-4:] /= end
        errors.append(delta)
    err = np.max(errors,axis=0)
    print('Run changes, absolute crossings and shares then relative end state',err)
    if not np.all(err<=3e-4):
        raise ArithmeticError('vacuum summaries')


def angles(order):
    # Resolve the collinear endpoints in t=(1+cos(theta))/2.
    breaks = 2.**(-np.arange(1,32))
    edges = np.r_[0., breaks[::-1], 1-breaks[1:], 1.]
    x, w = leggauss(order)
    a = edges[:-1,None]
    h = np.diff(edges)[:,None]
    return (a+h*(1+x)/2).ravel(), (h*w/2).ravel()


def transfer(mode,z,p,f,grid):
    # Parent mass is the energy unit. Direct angular average of separate
    # forward and reverse factors with boosted two-body energies.
    a,b = (.2*z,.4*z) if mode=='thermal' else (0.,0.)
    if a+b>=1:
        return 0.
    u = (1+a*a-b*b)/2
    v = 1-u
    k = np.sqrt(u*u-a*a)
    e = np.hypot(1.,p)
    t,w = grid
    # (e-p) and (v-k),(u-k) via their conjugates.
    boson = v/(e+p) + p*b*b/(v+k) + 2*p*k*t
    lepton = u/(e+p) + p*a*a/(u+k) + 2*p*k*(1-t)
    ferm = 1/(np.exp(np.minimum(lepton/z,700))+1)
    bose = 1/np.expm1(np.minimum(boson/z,700))
    decay = w @ ((1-ferm)*(1+bose))
    gain = w @ (ferm*bose)
    rate = decay+gain
    eq = gain/rate
    if abs(eq - 1/(np.exp(min(700.,e/z))+1))>1e-12:
        raise ArithmeticError('detailed balance')
    # h=1/32, eta=1e-6, q=1e-3, mu=.01 in the C++ call.
    depth = (1/64)*1e-6*.01/(G*1e-3*e) * (4*k*u)*rate
    return (f-eq)*(-np.expm1(-depth))


def collisions():
    test = r"""
int main() {
    double z,p,f;
    string mode;
    while(cin>>mode>>z>>p>>f){
        Run s(32,.01,1e-6,mode,20.,.00035,1.48,0,0);
        s.bins.resize(1);
        Cell &c=s.bins[0];
        c.f=f; c.w=1; c.p=p*.01; c.E=hypot(.01,c.p);
        cout<<setprecision(17)<<s.change(pow(z*.01/s.tc,4),1,.001)<<"\n";
    }
}
"""
    cases = list(itertools.product(('quantum','thermal'),
                 (.01,.1,.7,1.5,1.66666,1.66667,5.,100.),
                 (0.,1e-10,.05,1.,10.,50.,500.),(0.,.4,1.)))
    original = (HERE/'kinetics.cpp').read_text().split('int main(')[0]
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp)/'angle'
        subprocess.run(['g++','-O2','-std=c++17','-x','c++','-o',exe,'-'],
                       input=original+test,text=True,check=True)
        lines = ''.join('%s %.16g %.16g %.16g\n'%c for c in cases)
        raw = subprocess.check_output([exe],input=lines,text=True)
    estimates = np.fromstring(raw,sep=' ')
    if len(estimates)!=len(cases):
        raise ValueError('missing collision cases')
    errors = []
    for order in (8,16):
        grid = angles(order)
        refs = [transfer(*c,grid) for c in cases]
        errors.append(np.max(abs(estimates-refs)))
    print('Absolute differences for',len(cases),'collision cases',max(errors))
    if not np.all(np.asarray(errors)<1e-10):
        raise ArithmeticError('angle integral')


if __name__ == '__main__':
    collisions()
    compare(dict(solve_all()))
