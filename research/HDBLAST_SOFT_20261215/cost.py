"""Bounds and finite-basis trials for pair energy per transition. See cost.md."""
import argparse
import csv
from math import exp, expm1, hypot, pi, sqrt, isclose
from pathlib import Path

import numpy as np
from mpmath import iv
from scipy.linalg import eigh
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
iv.dps = 45
I = iv.mpf
P = sqrt(.9996)/2
MU = .01
FIELDS = ('eta horizon max_age delta_max multiplier x_floor sigma_floor '
          'ratio_floor sine trial4 trial8 trial16 trial32').split()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def bound(eta,T,seed):
    g,qi,mu = I('5.1e-7'),I(20),I('.01')
    K = iv.sqrt(1-4*mu**2)
    beta = I(seed['beta'])
    W = qi**2*I(seed['hidden_start'])
    Q = iv.sqrt(qi**2-W-(K**3/beta)*(iv.exp(3*T)-1)/3+W*iv.exp(-T))
    age = 2*(iv.exp(T/2)-1)/(g*Q)
    d0 = (1-K)/2
    d1 = iv.sqrt(K**2/4+(mu*iv.exp(T))**2)-K/2
    c = min(I(1),I('.5')+d1*age/(2*iv.pi))
    factor = 1/iv.sqrt(2)-(I('.5')+1/iv.pi)*(d1-d0)*age/2
    x = max(factor,I(0))*iv.pi/(iv.sqrt(c)*age)
    s = x**2/(x+d1)
    if s>d1:
        floor = 1+2*iv.exp(-T)*(s-d1)
    else:
        # Kinematic bound P/Omega(T) alone, weakest for the earliest birth.
        floor = (K/2)/(K/2+d1)
    for rate,limit in [('1e-4','1.253'),('1e-6','1.0247'),('1e-8','1.00186')]:
        if abs(eta-I(rate))<I('1e-15'):
            assert floor>I(limit)
    return [float(z.mid) for z in (eta,T,age,d1,c,x,s,floor)]


def trial(T,n):
    """First birth only. Positive Fourier moments via the two-time projection."""
    L = 2*expm1(T/2)/(20*5.1e-7)
    final = hypot(P,MU*exp(T))
    span = expm1(T/2)
    freq = np.arange(1,33)[None,:]*pi
    def modes(order):
        x,w = roots_legendre(order)
        r = ((x+1)/2)[:,None]
        mass = MU*(1+span*r)**2
        om = np.hypot(P,mass)
        gap = mass**2/(om+P)
        d = P*mass*(2*MU*span*(1+span*r))/(2*om**3)
        nodes,weights = roots_legendre(16)
        m = MU*(1+span*r*(1+nodes)/2)**2
        phase = L*r*((m*m/(np.hypot(P,m)+P)) @ (weights/2))[:,None]
        wave = np.exp(1j*phase)
        def mode(b,db):
            a = wave*b*np.sin(r*freq)
            B = L*gap*a-1j*wave*(db*np.sin(r*freq)+b*freq*np.cos(r*freq))
            return a,B
        plus,minus = np.sqrt((om+P)/om),np.sqrt(gap/om)
        return (r,w/2,mode(plus,-d/plus),mode(minus,d/minus))
    r,v,hi,lo = modes(n)
    s,w,hi2,lo2 = modes(n+1)
    J = np.outer(v,w)/(r-s.T)/(2*pi)
    def block(left,right):
        # Real quadratic form of the positive-frequency projection.
        def proj(f,g,h,j):
            raw = (f.conj().T*v) @ g / 2
            anti = f.conj().T @ J @ j - h.conj().T @ J.T @ g
            val = raw.real-anti.imag/2
            return (val+val.T)/2
        a,b = left
        c,d = right
        return proj(a,a,c,c),proj(a,b,c,d),proj(b,b,d,d)
    plus = block(hi,hi2)
    minus = block(lo,lo2)
    N = plus[1]+minus[1]+2*P*L*minus[0]
    S = (plus[2]+minus[2])/L+2*P*minus[1]
    assert min(np.linalg.eigvalsh(N))>0 and min(np.linalg.eigvalsh(S))>0
    out = []
    for size in (1,4,8,16,32):
        a,b = S[:size,:size],N[:size,:size]
        vals,x = eigh(a,b)
        y = x[:,0]/np.linalg.norm(x[:,0],1)
        mu = (y@a@y)/(y@b@y)
        assert isclose(mu,vals[0],rel_tol=2e-10)
        out.append((P+mu)/final)
    assert all(x>=y-1e-12 for x,y in zip(out,out[1:]))
    return out


def main(write):
    seed, = [r for r in read(HERE.parent/'HDBLAST_SEQUENCE_20261215'/'late.csv')
             if (r['case'],r['stretch'],r['drag'],r['start'],r['q0'],r['model'])==
             ('0-16384','1','0.3','20','0.333333333333','sweep')]
    records = []
    for d in read(HERE.parent/'HDBLAST_PLASMA_20261215'/'duration.csv'):
        row = bound(I(d['eta']),I(d['horizon']),seed)
        lo,hi = trial(row[1],112),trial(row[1],160)
        np.testing.assert_allclose(lo,hi,rtol=5e-10,atol=0)
        assert row[-1]<min(hi)
        records.append(row+hi)
    path = HERE/'cost.csv'
    if write:
        with path.open('w',newline='') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(FIELDS)
            w.writerows([[format(v,'.14g') for v in row] for row in records])
    saved = read(path)
    assert len(saved)==4 and list(saved[0])==FIELDS
    np.testing.assert_allclose([[float(r[k]) for k in FIELDS] for r in saved],
                               records,rtol=1e-9,atol=0)
    print('Checked',len(saved),'energy floors and 20 finite-space trials')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
