"""Single-crossing Dirac test for the local source. Run python -I -B benchmark.py."""
import json
from fractions import Fraction
from math import atan2, cos, exp, expm1, fsum, hypot, isfinite, log1p, pi, sin, sqrt
from pathlib import Path

import numpy as np

Q = .303
MU = .28611891
M2 = MU**2
ELL = (0., .1, .2, .4)
ARCHIVE = Path(__file__).resolve().with_suffix('.json')


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def combine(a, b, c, d):
    # First row of an SU(2) product. Rows two are (-b*,a*) and (-d*,c*).
    return a*c - b*d.conjugate(), a*d + b*c.conjugate()


def rotation(p, rho, h):
    # First row of exp[-ih(rho sigma_x + p sigma_z)].
    w = np.hypot(rho, p)
    z = -1j * np.sin(w*h) / w
    return np.cos(w*h) + p*z, rho*z


def propagate(beta, width, k, ell, half_window, n):
    """Fourth-order commutator-free propagation, independent of the spectrum."""
    rho = hypot(MU, ell)
    impulse = beta*width
    dt = 2*width*half_window/n
    chunk = min(32768, n)
    require((chunk & (chunk-1)) == 0 and n % chunk == 0, 'spinor subdivision')
    a, b = 1+0j, 0j
    for start in range(0, n, chunk):
        mid = np.arange(start, start+chunk) + .5 - n/2
        left = k + impulse*np.tanh((mid - sqrt(3)/6)*(dt/width))
        right = k + impulse*np.tanh((mid + sqrt(3)/6)*(dt/width))
        mean = (left + right)/2
        shift = (right - left)/sqrt(3)
        early = rotation(mean-shift, rho, dt/2)
        late = rotation(mean+shift, rho, dt/2)
        u, v = combine(*late, *early)
        while u.size > 1:
            u, v = combine(u[1::2], v[1::2], u[::2], v[::2])
        a, b = combine(u[0], v[0], a, b)
    i, f = (atan2(rho, k+p)/2 for p in (-impulse, impulse))
    up = -a*sin(i) + b*cos(i)
    down = b.conjugate()*sin(i) + a.conjugate()*cos(i)
    return float(abs(up*cos(f)+down*sin(f))**2), float(abs(abs(up)**2 + abs(down)**2 - 1))


def spectrum(e, width, x, z):
    """Return exact P / P_local, H and (H_local - H) for z = mu^2 + ell^2."""
    lo, hi = e*width/(1+x), e*width/(1-x)
    a, b = hypot(lo, sqrt(z)), hypot(hi, sqrt(z))
    # Rationalize both sqrt(d^2+z)-d and its deviation from z/(2d).
    H = pi*width*z*(1/(lo+a)+1/(hi+b))
    delta = pi*width*z*z/2*(1/(lo*(lo+a)**2) + 1/(hi*(hi+b)**2))
    # D_i = T*w_i - H/(2*pi), positive also on the tails.
    # D_min = A*T*(1 - 2Ax/(w_hi+w_lo)).
    AT = e*width**2/(1-x*x)
    dmin = AT*((1-x)+H/(2*pi*AT))/(1+H/(2*pi*AT))
    dmax = 2*AT - dmin
    ratio = exp(delta)
    for d in (dmin, dmax):
        ratio *= expm1(-2*pi*d)/expm1(-2*pi*d-H)
    return ratio, H, delta


def uniform(e=.01, width=1000., slope=5e-6):
    """Upper bounds evaluated at the smallest e,T and largest |e'|."""
    r = width**-2 + .75*(slope/e)**2
    B, gamma = pi*r/(4*e**3), r/(2*pi*e)
    flux = exp(B*M2**2)*(1+gamma*(1+pi*M2/e))
    return dict(e_min=e, width_min=width, slope_max=slope, B_max=B, gamma_max=gamma,
                mode_ratio_upper=[exp(B*(M2+l*l)**2) for l in ELL],
                flux_ratio_upper=flux)


def enclosure(e, width, x):
    """Two-sided estimate using concavity and the second derivative at H_0."""
    _, H, delta = spectrum(e, width, x, M2)
    u = 1-x*x
    c = 1/(2*pi*e*width**2)
    h = H*u*c
    j = 1+H*c*(1+x*x*(3+3*h+h*h)/(1+h)**3)
    jp = c*(1+3*x*x/(1+h)**4)
    jpp = -12*c*c*x*x*u/(1+h)**5
    floor = expm1(-2*pi*e*width**2/(1+x))**2
    return exp(delta)*floor*(j+jp+jpp), exp(delta)*(j+jp)


QUAD = {n: np.polynomial.laguerre.laggauss(n) for n in (32, 64)}


def crossing(e, width, x):
    """Compute transverse flux without using the inverse Jacobian."""
    beta = e/(1-x*x)
    slope = 2*e*x/width
    mode_ratio = [spectrum(e, width, x, M2+l*l)[0] for l in ELL]
    local = e*e/(4*pi**3)*exp(-pi*M2/e)
    ratios = [fsum(w*spectrum(e, width, x, M2+e*t/pi)[0]
                   for t, w in zip(nodes, weights)) for nodes, weights in QUAD.values()]
    lo, hi = enclosure(e, width, x)
    ratio = ratios[-1]
    require(lo*(1-2e-12) < ratio < hi*(1+2e-12), 'flux enclosure')
    require(abs(ratio/ratios[0]-1) < 2e-11, 'flux quadrature')
    return dict(e=e, abs_slope=slope, width=width, x=x, peak=beta, k=beta*width*x,
                mode_ratios=mode_ratio, flux_local=local, flux_exact=local*ratio,
                flux_ratio=ratio, flux_bounds=[lo, hi], flux_ratio_32=ratios[0])


def small_field(e, width=1000.):
    """Envelope for all Sauter crossings with field <= e and T >= width."""
    h = 2*pi*M2/(e + hypot(e, 2*MU/width))
    return e/(4*pi**2)*exp(-h)*(e/pi + 2*(h+1)/(pi*width)**2)


def certify():
    """Rational checks on the rounded analytic bounds, independent of quadrature."""
    lo, hi = Fraction('3.14159265'), Fraction(355, 113)
    m, t, d = Fraction(str(MU)), 1000, Fraction('5e-6')
    for starts, cap in (('.01', '1.006779'), ('.02', '1.000805'), ('.03', '1.000251')):
        e = Fraction(starts)
        r = Fraction(1, t*t) + 3*(d/e)**2/4
        y = hi*r*m**4/(4*e**3)
        require(0 < y < 3, 'Taylor ratio')
        exp_upper = 1 + y + y*y/(2*(1-y/3))
        require(exp_upper*(1+r*(1+hi*m*m/e)/(2*lo*e)) < Fraction(cap), 'flux bound')
    e = Fraction('.01')
    upper = Fraction('.01001635943')
    require(upper**2 > e*e + 4*(m/t)**2, 'root bound')
    h = 2*lo*m*m/(e+upper)
    total = term = Fraction(1)
    for i in range(1, 81):
        term *= h/i
        total += term
    top = e*(e/lo + 2*(h+1)/(lo*t)**2)/(4*lo**2*total)
    require(top < Fraction('5.585e-18'), 'small-field bound')


def spinor_check(e, width, x, ell, levels):
    peak = e/(1-x*x)
    k = peak*width*x
    ratio, _, _ = spectrum(e, width, abs(x), M2+ell**2)
    local = exp(-pi*(M2+ell**2)/e)
    target = ratio*local
    C = 20
    tail = 2*peak*width**2*log1p(exp(-2*C))
    records = []
    for level in levels:
        p, drift = propagate(peak, width, k, ell, C, 2**level)
        require(drift < 2e-8, 'spinor norm')
        records.append(dict(steps=2**level, probability=p, norm_drift=drift))
    for run in records[-2:]:
        require(abs(run['probability']/target-1) < 2e-7, 'resolved spinor probability')
    require(tail/sqrt(target) < 4e-7, 'spinor tail amplitude')
    return dict(e=e, width=width, peak=peak, k=k, ell=ell, half_window=C, tail=tail,
                local=local, exact=target, runs=records)


def calculate():
    certify()
    fields = (.01, .015, .02, .03, .05, .1)
    ceilings = [uniform(e) for e in fields]
    cases = []
    for e in fields:
        for d in (1e-7, 1e-6, 5e-6):
            # x=1/sqrt(3) also has |e'| maximal along the full pulse.
            for x in (.25, 1/sqrt(3), .9):
                cases.append(crossing(e, max(1000., 2*e*x/d), x))
        cases.append(crossing(e, 1000., 0.))
        if e > .01:
            cases.append(crossing(e, 1000., .005/(2*e)))
    bound = ceilings[0]['flux_ratio_upper']
    require(bound < 1.006779, 'uniform ceiling')
    for row in cases:
        require(1-2e-12 < row['flux_ratio'] < bound, 'crossing flux')
        for value, maximum in zip(row['mode_ratios'], ceilings[0]['mode_ratio_upper']):
            require(1-2e-12 < value < maximum, 'crossing mode')

    narrow = [crossing(.01, t, t/4000.) for t in (20., 100., 250., 500.)]
    tails = [crossing(e, 4000., sqrt(1-e/.1)) for e in (.01, .005, .002, .001, .0005)]
    envelopes = [small_field(row['e']) for row in tails]
    require(all(row['flux_exact'] < top for row, top in zip(tails, envelopes)), 'tails')
    require(envelopes[0] < 5.585e-18 and narrow[0]['flux_ratio'] > 1925., 'stress cases')
    b = 1000*pi
    outside_log = (-b*MU + np.log((MU+1/b)/(b*pi)**2))/np.log(10.)
    require(outside_log < -398., 'outside the crossing band')

    spinors = [spinor_check(.01, 1000., .25, 0., (17, 18, 19)),
               spinor_check(.01, 1000., -.25, .1, (17, 18, 19)),
               spinor_check(.1, 1000., .025, 0., (20, 21, 22)),
               spinor_check(.01, 20., .005, 0., (10, 12, 14))]
    require(spinors[0]['runs'][0]['probability'] > 100*spinors[0]['exact'],
            'under-resolved control')
    return dict(q=Q, mu=MU, ell=list(ELL), uniform=ceilings, smooth=cases,
                matched_narrow=narrow, tails=tails, tail_envelopes=envelopes,
                noncrossing_log10_bound=float(outside_log), spinors=spinors)


def compare(now, saved, path='benchmark'):
    if isinstance(now, dict):
        require(now.keys() == saved.keys(), path)
        for key in now:
            compare(now[key], saved[key], path+'/'+key)
    elif isinstance(now, list):
        require(len(now) == len(saved), path)
        for i, entry in enumerate(now):
            compare(entry, saved[i], path+'/'+str(i))
    else:
        tolerance = 3e-12*abs(now)
        if path.endswith('/probability'):
            tolerance = 3e-6*abs(now)
        elif path.endswith('/norm_drift'):
            tolerance = 2e-8
        require(isfinite(saved) and abs(saved-now) <= tolerance, path)


if __name__ == '__main__':
    data = calculate()
    compare(data, json.loads(ARCHIVE.read_text(encoding='utf-8')))
    print(json.dumps(dict(smooth=len(data['smooth']),
                          flux_ceiling=data['uniform'][0]['flux_ratio_upper'],
                          weak_tail_ceiling=data['tail_envelopes'][0],
                          spinors=len(data['spinors'])), indent=2, allow_nan=False))
