"""Matched receiver and clock mismatch for a prescribed pulse and velocity."""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.special import roots_legendre

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from wall import ROOT as s, W, beam, run


def ports(c, p, l, h, v):
    k = s*(c+p)
    rate = 2*(c*l+p*h)-k*v
    return c*rate-l, p*rate-h, k*rate


def check():
    # Arbitrary actual inputs. No restriction to the matched trajectory.
    rng = np.random.default_rng(20270101)
    l, h, v, angle = rng.normal(size=(4, 20000))
    c, p = np.cos(angle), np.sin(angle)
    b, y, force = ports(c,p,l,h,v)
    assert np.max(abs(b*b+y*y+force*v-l*l-h*h))<3e-13
    q = l-s*v
    b, y, force = ports(c,p,l,0,v)
    r = c*q-p*l
    assert np.max(abs(b-(c+p)*r))<1e-13
    assert np.max(abs(y-q+(c-p)*r))<1e-13
    assert np.max(abs(force-s*(l+q)-2*s*p*r))<1e-13
    A = np.hypot(l,q)
    u, w = l/A, q/A
    b, y, force = ports(u,w,l,0,v)
    assert np.max(abs(b)+abs(y-q)+abs(force-s*(l+q)))<1e-13
    assert np.max(abs(force**2-(s*(u+w))**2*(2*l*l-force*v)))<2e-12


def compare():
    track = []
    gain, status, err, data = run(0.,tight=True,method='LSODA',track=track)
    assert abs(gain-63.7001960662)<1e-6 and err<1e-10 and status=='slow'
    off = data['off'][0]

    def incident(t):
        states = np.empty((8,len(t)))
        for f in track:
            mask = (t>=f.t_min)&(t<=f.t_max)
            if np.any(mask):
                states[:,mask] = f(t[mask])
        N,H,w,m,phi,v,_,_ = states
        z = .5*np.exp(-N)
        # Independently infer x from the constraint at the chosen branch.
        x = np.sqrt(1+H*H+z*z-m*z**4)+H
        power = np.array([beam(a,b) for a,b in zip(w,m)])
        return np.sqrt(.5*power*z**5)/x, v, z**-3

    def metrics(delay, order):
        cuts = [0.,off+max(0.,delay)]
        for f in track[:3]:
            cuts.extend((f.t_max, f.t_max+delay))
        cuts = sorted(set(cuts+[delay]))
        nodes, weights = roots_legendre(order)
        accum = np.zeros(4)
        for left,right in zip(cuts[:-1],cuts[1:]):
            if left<0:
                continue
            t = left+(right-left)*.5*(1+nodes)
            l,v,area = incident(t)
            q = l-s*v
            ref = np.clip(t-delay,0.,off)
            a,u,_ = incident(ref)
            d = a-s*u
            a[ref==0.] = d[ref==0.] = 1.
            A = np.hypot(a,d)
            b,_,force = ports(a/A,d/A,l,0.,v)
            target = s*(l+q)
            # Normalize the force by the target on the same fixed window.
            accum += .5*(right-left)*(
                np.array([l*l,b*b,(force-target)**2,target**2])@(weights*area))
        return accum[1]/accum[0], np.sqrt(accum[2]/accum[3])

    rows = []
    for delay in (0., .0001, .001, .01, .05, .1):
        low, high = metrics(delay,256), metrics(delay,512)
        assert np.allclose(low, high, rtol=1e-6, atol=1e-15), (delay,low,high)
        print(delay, *high)
        rows.append((delay,*high))
    assert rows[0][1]<1e-26 and rows[0][2]<1e-13
    return rows


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
    rows = compare()
    path = HERE/'timing.csv'
    if sys.argv[1:]==['--write']:
        with path.open('w',newline='') as file:
            w = csv.writer(file,lineterminator='\n')
            w.writerow(['delay','reflected','force_rms_relative'])
            w.writerows(rows)
    saved = np.loadtxt(path,delimiter=',',skiprows=1)
    assert np.allclose(saved,rows,rtol=1e-5,atol=1e-14)
