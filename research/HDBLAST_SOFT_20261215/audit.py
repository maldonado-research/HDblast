"""Compare the soft spectrum with a two-time calculation, integrating angles first."""
import argparse
import csv
from math import expm1, factorial, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
MU = .01
P0 = sqrt(1-4*MU**2)/2
EDGE = MU**2/(1+2*P0)
SCALE = 2/(20*5.1e-7)
RATIOS = (0., .0001, .01, .1, 1., 2.)
NAMES = ('box', 'hann', 'odd')


def moments(x):
    """j0(x)-1 and j1(x)/x-1/3. The subtractions occur symbolically."""
    assert np.max(abs(x)) < 3.4
    v = -x*x
    z = h = 0.
    for n in range(18, 0, -1):
        z = v*(z+1/factorial(2*n+1))
        h = v*(h+(2*n+2)/factorial(2*n+3))
    return z, h


def phase(u, du, p):
    """Integral of Omega-P in conformal time, before subtracting k Delta chi."""
    assert np.max((MU*(u+du)**2/p)**2) < .0015
    log = np.log1p(du/u)
    amp = SCALE*p*u
    val = 0.
    for n in range(1, 9):
        amp = amp*((1.5-n)/n)*(MU*u*u/p)**2
        val += amp*np.expm1((4*n+1)*log)/(4*n+1)
    return val


def compare_nodes(eta, T, order):
    # Integrate birth in u = exp(z/2) and time in the fractional interval r.
    nodes, weights = leggauss(order)
    nodes, weights = (1+nodes)/2, weights/2
    width = expm1(.5*T)
    r = nodes[None, :]
    u = 1+width*nodes[:, None]
    gap = width*(1-nodes[:, None])
    du = gap*r
    p = P0*u**2
    L = SCALE*gap
    birth = 320*eta/pi*p**2*2*width*weights[:, None]/u
    mass = MU*(u+du)**2
    om = np.hypot(p, mass)
    minus = mass/np.sqrt(om*(om+p))
    plus = np.sqrt((om+p)/om)
    ph = phase(u, du, p)
    diff = ph[:, :, None]-ph[:, None, :]
    lag = L[:, :, None]*(r[:, :, None]-r[:, None, :])
    hann = np.sin(pi*r)**2
    profiles = (np.ones_like(r), hann, hann*np.sin(2*pi*r))
    pairs = []
    for w in profiles:
        m = weights*L*w*minus
        b = weights*L*w*plus
        pairs.append((m[:, :, None]*m[:, None, :], b[:, :, None]*b[:, None, :],
                      m.sum(axis=1, keepdims=True)**2, b.sum(axis=1, keepdims=True)**2))

    result = {}
    for ratio in RATIOS:
        k = EDGE*ratio
        x = k*lag
        delta = diff-x
        dc = -2*np.sin(.5*delta)**2
        j, h = moments(x)
        # Subtract the zero-lag kernel to avoid cancellation for the odd window.
        d = k*k/(2*p)
        adj = d[:, :, None]*(h*np.cos(delta)+dc/3)
        rest = (p[:, :, None]*(j*np.cos(delta)+dc)
                + k*x*(h+1/3)*np.sin(delta)-adj)
        for name,(mm,bb,m0,b0) in zip(NAMES,pairs,strict=True):
            base = (p-d/3)*m0+(d/3)*b0
            correction = (mm*rest+bb*adj).sum(axis=(1,2))[:,None]
            answer = float((birth*(base+correction)).sum())
            assert 0 < answer < np.inf
            result[(eta,name,ratio)] = answer
    return result


def asymptotic():
    # First continue k f_H to k=0, then vary T at fixed physical parameters.
    eta = 1e-4
    kappa = 2*P0
    slope = kappa*(1+kappa)/2
    omega = EDGE*SCALE
    estimates = []
    for j in range(5):
        T = .000252628/2**j
        raw = compare_nodes(eta,T,36)
        leading = 320*eta/pi*P0**3*(4*EDGE)*(SCALE/2)**2*T**3/3
        ratio = (3/5)*T*T*(3/(16*pi))**2*(slope*slope+omega*omega)
        values = [raw[eta,w,0.]/leading for w in NAMES]
        estimates.append(np.array(values)/[1.,.25,ratio])
    errors = abs(np.array(estimates)-1)
    print('Relative errors in short-time approximations, first and last',
          errors[0],errors[-1])
    assert np.max(errors[0]) < .00114
    assert np.max(errors[-1]) < .000071
    change = errors[1:]/errors[:-1]
    assert np.all((change>.48)&(change<.52))


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main(folder):
    prior = folder.parent/'HDBLAST_PLASMA_20261215'/'duration.csv'
    coarse, fine = {}, {}
    for row in rows(prior):
        eta, T = float(row['eta']), float(row['horizon'])
        coarse.update(compare_nodes(eta,T,24))
        fine.update(compare_nodes(eta,T,36))
    assert len(fine) == 72
    asymptotic()
    measured = {}
    for row in rows(folder/'spectrum.csv'):
        key = (float(row['eta']),row['window'],float(row['ratio']))
        if key in fine:
            assert key not in measured
            measured[key] = float(row['kf'])
    assert measured.keys()==fine.keys()
    for label,vals in [('order change',coarse),('independent spectrum',measured)]:
        rel = max(abs(vals[key]/val-1) for key,val in fine.items())
        err = max(abs(vals[key]-val) for key,val in fine.items())
        print('72 comparisons,',label,'max relative',rel,'max absolute',err)
        assert rel < 1e-8


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source',type=Path,default=HERE,help='study directory')
    main(parser.parse_args().source.resolve())
