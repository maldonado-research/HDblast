"""Recompute the response and the conditional geometry comparisons."""
import argparse
import csv
import sys
from math import exp, isclose, log, pi, sqrt
from pathlib import Path
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from wall import run
from spectator import transfer

HUBBLE = 299792.458/70     # Mpc
PHOTON = 2.72548*8.617333262e-14   # GeV
HC = 1.973269804e-16/3.0856775814913673e22  # GeV Mpc
GS, GS0 = 106.75, 43/11
HIGH, KSTAR, TARGET = .20, .05, 2.1e-9
KLIM = .001
MIN_ELL = (.5*HIGH*HUBBLE/sqrt(KLIM))**1.5
TAUS = (0., .001, .002, .0025, .003, .0032, .00343, .0036, .004, .0045,
        .005, .006, .007, .01, .0116913, .0116915, .05, .1, .2, .5, 1.)
PAIRS = ((0., .9983), (0., .9984), (.005, .999), (.005, .9991),
         (.01, .9997), (.01, .9998))


def theta(r):
    return (180*r/(pi**2*GS))**.25


def geometry(tau, out, segment):
    end = out['cut']
    C = 2*exp(end[1])*theta(end[7])*(GS/GS0)**(1/3)*HC/PHOTON
    floor_k = (HUBBLE/(C*sqrt(KLIM)))**2
    floor_p = (HIGH*C/2)**6
    assert max(floor_p, floor_k) >= MIN_ELL

    def spectrum(t, X):
        n, H, _, _, _, v, r, _ = segment(t)
        assert v < 0 and r > 0
        ell = (2*exp(n)*H/(KSTAR*C))**2
        seed, kicks = transfer(H, tau, X) if X else (1., 0.)
        temp = theta(r)*sqrt(ell)/H
        ratio = seed+kicks*temp
        residual = log(H**4*ratio/(24*pi**2*v*v*ell**2*TARGET))
        return residual, n, ell, seed, kicks*temp, temp, H

    left, right = max(out['turn'][0], out['off'][0])+.05, out['end'][0]
    assert segment.t_min <= left < right <= segment.t_max
    for X in (0., 2., 5.):
        tf = brentq(lambda t: spectrum(t,X)[2]-max(floor_p,floor_k),
                    left, right, xtol=1e-12)
        diff, _, _, initial, noise, _, _ = spectrum(tf,X)
        needed = (initial+noise)*exp(-diff)
        fraction = (needed-noise)/initial
        t = brentq(lambda t: spectrum(t, X)[0], left, right, xtol=1e-12)
        residual, n, ell, seed, hot, temp, H = spectrum(t, X)
        assert abs(residual)<1e-8
        K, chi = (HUBBLE/(C*sqrt(ell)))**2, HIGH*C/(2*ell**(1/6))
        assert isclose(K*chi**2, (.5*HIGH*HUBBLE/ell**(2/3))**2, rel_tol=1e-11)
        assert (ell>=max(floor_k, floor_p)) == (K<=KLIM and chi<=1)
        yield dict(tau=tau, X=X, C_Mpc=C, ell_floor=max(floor_k, floor_p),
                   ell=ell, pivot_N=n, K=K, chi=chi, both=int(K<=KLIM and chi<=1),
                   T_over_H=temp, seed=seed, thermal=hot, initial_pL=X*H,
                   floor_variance=needed, floor_seed_multiplier=fraction)


def table(name, rows, write):
    path = HERE/name
    if write:
        with path.open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open(newline='') as f:
        for actual, saved in zip(rows, csv.DictReader(f), strict=True):
            assert actual.keys()==saved.keys()
            for key, x in actual.items():
                assert isclose(x, float(saved[key]), rel_tol=3e-6, abs_tol=2e-10), (
                    name, key, x, saved[key])


def check(write):
    rows, fits = [], []
    base = {}
    for tau, eta in [(t, 1.) for t in TAUS]+list(PAIRS):
        track = []
        gain, state, error, out = run(tau, eta, True, 'LSODA', track=track)
        print(tau,eta,f'{gain:.10f}',state,error,flush=True)
        assert state=='slow' and error<5e-10
        assert .9336 < out['off'][4] < .9337
        assert abs(out['off'][4]-out['cut'][4])<1e-10
        rows.append(dict(tau=tau, eta=eta, gain=gain,
                         start_t=out['start'][0] if gain else 0.,
                         end_t=out['end'][0] if gain else 0.,
                         off_t=out['off'][0], off_m=out['off'][4], off_storage=out['off'][9],
                         cut_t=out['cut'][0], cut_N=out['cut'][1],
                         cut_r=out['cut'][7], cut_share=out['cut'][-1]))
        base[tau, eta] = gain
        if eta==1 and tau <= .0116915:
            assert out['cut'][-1]>.9999 and out['cut'][-2]<0
            fits.extend(geometry(tau, out, track[-1]))
    assert base[.0116913,1] > 60 > base[.0116915,1]
    for low, high in zip(PAIRS[::2], PAIRS[1::2]):
        assert base[low]<60<base[high]
    assert abs(base[0.,1]-63.7001960662)<1e-6
    for tau in (.00343, .0116913, .0116915, .2, 1.):
        gain, state, error, _ = run(tau, tight=True)
        print('Radau',tau,gain,error,flush=True)
        assert error<1e-10 and state=='slow' and abs(gain-base[tau,1]) < 1e-6
    print('Universal length floor for the chosen tests',MIN_ELL)
    assert all(f['ell']<MIN_ELL for f in fits if f['X']==0)
    assert any(f['both'] and f['X']==2 for f in fits)
    table('response.csv', rows, write)
    table('scales.csv', fits, write)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    check(parser.parse_args().write)
