"""Free daughter spectra, first-unit crossings and local Pauli excesses."""
import argparse
import csv
from math import exp, expm1, log, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import make_interp_spline
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
RATES = (1e-10, 1e-8, 1e-6, 1e-4)
TIMES = (.125, .625, *range(1, 13))
MU, G, QI, N = .01, 5.1e-7, 20., 160
K = sqrt(1-4*MU**2)
LO, HI = MU**2/(1+K), (1+K)/4
BNU = (4/7)*10.75*(10.75/106.75)**(1/3)
HEADER = ('eta', 'n', 'first_H_lower', 'first_H_upper', 'first_L_lower',
          'first_L_upper', 'peak_L', 'peak_H', 'energy_excess_L',
          'number_excess_L', 'visible', 'heat_rel', 'peak_rel_change',
          'energy_abs_change', 'number_abs_change')


def seed(root):
    with (root/'HDBLAST_SEQUENCE_20261215'/'late.csv').open() as f:
        row, = [r for r in csv.DictReader(f) if
                (r['case'], r['stretch'], r['start'], r['model'], r['q0']) ==
                ('0-16384', '1', '20', 'sweep', '0.333333333333')]
    return float(row['beta']), QI**2 * float(row['hidden_start'])


def phi(t, n):
    return exp(1.25*t)*expm1(2.25*min(t, 2*n-t))/4.5


def integral(t, n):
    """Integral of phi from 0 to t for 0 <= t <= 2n."""
    u = min(t, n)
    value = expm1(3.5*u)/3.5-expm1(1.25*u)/1.25
    if t > n:
        z = t-n
        value += -exp(3.5*n)*expm1(-z)-exp(1.25*n)*expm1(1.25*z)/1.25
    return value/4.5


def peak_bounds(n, eta, degrees, beta, W, check=False):
    """Continuum bounds independent of sampled Hubble histories."""
    if n == 0:
        return 0., 0.
    t = brentq(lambda t: phi(t, n)-2*integral(t, n), n, 2*n, xtol=1e-15)
    if check:
        direct = quad(lambda w: phi(w, n), 0, t, points=[n], epsabs=1e-19)[0]
        if abs(integral(t, n)/direct-1) > 1e-10:
            raise ArithmeticError('shape integral')
    C = eta*MU**2/G
    j = QI**2-W-K**3*expm1(3*n)/(3*beta)
    qfloor = sqrt(j+W*exp(-n))
    tau = beta*j*exp(-1.5*n)/(K**2*QI)
    R = sqrt(1+4*MU**2*expm1(2*n))
    h = (R+K)/(1+K)
    survival = exp(-2*C*exp(2.5*n)*n/qfloor)
    scale = 2*N*K**2*C/(degrees*QI*LO**2)*exp(-2*t)*integral(t, n)
    if not (j > 0 and 2*n < log(HI/LO) and scale > 0):
        raise ArithmeticError('early bounds outside domain')
    return scale*(-expm1(-tau))*survival/R, scale*QI*h**2/qfloor


def crossing(eta, degrees, beta, W):
    def bounds(n, check=False):
        return peak_bounds(n, eta, degrees, beta, W, check)
    # Widen numerical roots, then check inequalities at the actual endpoints.
    lo = brentq(lambda n: bounds(n)[1]-1, 0, .8, xtol=1e-15)*(1-1e-7)
    hi = brentq(lambda n: bounds(n)[0]-1, 0, .8, xtol=1e-15)*(1+1e-7)
    if not (0 < lo < hi < .8 and bounds(lo, True)[1] < 1-1e-8
            and bounds(hi, True)[0] > 1+1e-8):
        raise ArithmeticError('failed first-unit bracket')
    return lo, hi


def background(root, eta, beta, W, degree):
    with (root/'HDBLAST_PORTAL_20261215'/'history.csv').open() as f:
        rows = [r for r in csv.DictReader(f)
                if float(r['eta']) == eta and r['channel'] == 'vacuum']
    t, excess, visible = np.array([[float(r[key]) for key in
                                    ('n', 'excess', 'visible')] for r in rows]).T
    if not np.array_equal(t, np.arange(97)/8):
        raise ValueError('vacuum history grid')
    Y = BNU*W/excess
    log_total = make_interp_spline(t, np.log(Y+W), k=degree)

    def q(n):
        return np.exp(.5*log_total(n)-2*n)

    def rhs(n, log_J):
        H = q(n)
        tau = beta*np.exp(log_J-3*n)/(H*K*K)
        return (K/H)*np.expm1(-tau)/tau

    sol = solve_ivp(rhs, [0, 5], [log(QI**2-W)], method='DOP853', rtol=1e-12,
                    atol=1e-13, dense_output=True, max_step=.125)
    if not (sol.success and sol.y[0, -1] < log(1e-60) and abs(q(0)-QI) < 1e-8):
        raise ArithmeticError('background or residual field')

    def births(n):
        log_J = sol.sol(n)[0]
        return -2*np.exp(log_J)*rhs(n, log_J)
    return q, births, visible, Y*visible


def panel(order):
    # Legendre antiderivative as in the portal Volterra check, on [0,1].
    x, w = leggauss(order)
    p = legvander(x, order)
    u = p[:, 1:].copy()
    u[:, 0] += 1
    u[:, 1:] -= p[:, :-2]
    return (1+x)/2, w/2, .25*(u @ p[:, :-1].T)*w


def packets(q, births, eta, steps):
    order = 4
    x, w, A = panel(order)
    h, end, cut = 1/steps, 12*steps, 5*steps
    u = (np.arange(cut)[:, None]+x)*h
    weights = births(u.ravel()).reshape(u.shape)*h*w
    C = eta*MU**2/G
    panels = (np.arange(end)[:, None]+x)*h
    times, kmin, kmax, counts = [], [], [], []
    for i, birth in enumerate(u):
        # Integrate decays only after birth, including the first partial panel.
        v = np.broadcast_to(panels[i:], (order, end-i, order)).copy()
        width = np.full(v.shape[:2], h)
        width[:, 0] = (i+1)*h-birth
        v[:, 0, :] = birth[:, None]+width[:, 0, None]*x
        p = .5*K*np.exp(birth[:, None, None])
        a = np.exp(v)
        E = np.hypot(MU, p/a)
        hazard = C/(q(v)*E)*width[:, :, None]
        depth = hazard @ A.T
        depth[:, 1:, :] += np.cumsum(hazard @ w, axis=1)[:, :-1, None]
        if depth.min() < 0:
            raise ArithmeticError('negative optical depth')
        counts.append((weights[i, :, None, None]*np.exp(-depth)*hazard*w).ravel())
        kmax.append((.5*(a*E+p)).ravel())
        kmin.append((.5*(a*MU)**2/(a*E+p)).ravel())
        times.append(v.ravel())
    return tuple(np.concatenate(z) for z in (times, counts, kmin, kmax))


def spectrum(count, kmin, kmax, beta):
    """Exact angular integration for the discrete decay quadrature."""
    if not (count.min() >= 0 and np.all(kmax > kmin) and kmin.min() > 0):
        raise ArithmeticError('packet support')
    c = N*beta/(4*12)
    weight = count/(kmax-kmin)
    k = np.r_[kmax, kmin]
    idx = np.argsort(-k)
    x = k[idx]
    l, r = x[1:], x[:-1]
    jumps = np.r_[weight, -weight][idx]
    z = np.cumsum(jumps, dtype=np.longdouble)[:-1].astype(float)
    if z.min() < -1e-10*z.max():
        raise ArithmeticError('negative spectrum')
    z = np.maximum(z, 0.)
    peak = np.max(c*z/(l*l), where=(l < r), initial=0.)
    upper2 = np.clip(c*z, l*l, r*r)
    upper = np.sqrt(upper2)
    e_over = .5*(upper2-l*l)*(z-(upper2+l*l)/(2*c))
    n_over = (upper-l)*(z-(upper2+l*upper+l*l)/(3*c))
    E = .5*np.sum(count*(kmax+kmin))
    D = count.sum()
    if max(abs(.5*np.sum((r*r-l*l)*z)/E-1), abs(np.sum((r-l)*z)/D-1)) > 1e-10:
        raise ArithmeticError('angular moment test')
    return peak, e_over.sum()/E, n_over.sum()/D, 2*E


def sample(root, eta, beta, W, steps, degree):
    q, births, share, V = background(root, eta, beta, W, degree)
    v, count, kmin, kmax = packets(q, births, eta, steps)
    data = []
    for n in TIMES:
        j = int(n*8)
        mask = v < n
        peak, xe, xn, heat = spectrum(count[mask], kmin[mask], kmax[mask], beta)
        data.append([peak, xe, xn, share[j], heat/V[j]-1])
    return np.array(data)


def calculate(root):
    beta, W = seed(root)
    for eta in RATES:
        H = crossing(eta, 4, beta, W)
        L = crossing(eta, 12, beta, W)
        if H[1] >= L[0]:
            raise ArithmeticError('overlapping brackets')
        prev = sample(root, eta, beta, W, 8, 3)
        for steps, tol in [(16, [.02, 3e-4, 1e-4]), (32, [.01, 5e-5, 2e-5])]:
            data = sample(root, eta, beta, W, steps, 5)
            change = abs(prev[:, :3]-data[:, :3])
            change[:, 0] /= data[:, 0]
            if not np.all(change <= tol):
                raise ArithmeticError('spectrum refinement')
            prev = data
        if not (np.all(abs(data[:, 4]) < 6e-5) and np.all(data[:, 0] > 0)
                and np.all((0 <= data[:, 1:3]) & (data[:, 1:3] <= 1))):
            raise ArithmeticError('portal energy or occupancy')
        for n, (peak, xe, xn, visible, err), delta in zip(TIMES, data, change):
            yield (eta, n, *H, *L, peak, 3*peak, xe, xn, visible, err, *delta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', type=Path, default=HERE.parent,
                        help='directory containing the two prior study folders')
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    rows = list(calculate(args.source))
    path = HERE/'source.csv'
    if args.write:
        with path.open('w', newline='') as f:
            out = csv.writer(f, lineterminator='\n')
            out.writerow(HEADER)
            out.writerows([[format(x, '.12g') for x in row] for row in rows])
    with path.open() as f:
        saved = csv.reader(f)
        if tuple(next(saved)) != HEADER:
            raise ValueError('source columns')
        actual = np.array(list(saved), dtype=float)
    expected = np.array(rows)
    if actual.shape != (56, len(HEADER)) or not np.array_equal(actual[:, :2], expected[:, :2]):
        raise ValueError('source grid')
    np.testing.assert_allclose(actual[:, 2:], expected[:, 2:], rtol=1e-8, atol=2e-11)
    print('Checked 56 free spectra and eight first-unit brackets')
    print('Max abs relative heat error and final three changes', abs(expected[:, -4:]).max(axis=0))


if __name__ == '__main__':
    main()
