"""Recompute entropy conversion and pivot fits in the common-time model."""
import argparse
import csv
import sys
from pathlib import Path
from math import exp, log, sqrt, pi, isclose
from scipy.optimize import brentq
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from history import run
from transfer import results, coefficients

GS,GS0,PHOTON = 106.75,43/11,2.72548*8.617333262e-14
HC = 1.973269804e-16/3.0856775814913673e22
HUBBLE, KSTAR, HIGH, TARGET = 299792.458/70,.05,.20,2.1e-9
TAUS = (.001,.002,.0025,.003,.0032,.00343,.0036,.004,.0045,.005,.006,.007,.01,
        .0116913,.0116915)
PREPS = ('0','least_work','.5','1')


def theta(r):
    return (180*r/(pi**2*GS))**.25


def calculate(tau,method='LSODA',order=48):
    track = []
    gain,status,error,events = run(tau,True,method,track=track)
    assert error<1e-9 and status=='slow' and events['cut'][-1]>.9999
    assert .93364<events['off'][4]<.93365
    seg = track[-1]
    end = events['cut']
    C = 2*exp(end[1])*theta(end[7])*(GS/GS0)**(1/3)*HC/PHOTON
    min_length = max((HUBBLE/(C*sqrt(.001)))**2,(HIGH*C/2)**6)
    lo = max(events['off'][0],events['turn'][0])+.1
    hi = brentq(lambda t: seg(t)[0]-19.,lo,events['end'][0])

    def state(t):
        n,H,_,_,_,v,r,_,_ = seg(t)
        ell = (2*exp(n)*H/(KSTAR*C))**2
        T = theta(r)*sqrt(ell)/H
        required = TARGET*24*pi*pi*v*v*ell*ell/H**4
        return n,H,ell,T,required

    def fit(t):
        n,H,ell,T,required = state(t)
        p = results(H,tau,X,T,prep,order)
        return log(p['variance']/required),p

    tf = brentq(lambda t:state(t)[2]-min_length,lo,hi)
    _,Hf,_,Tf,Sf = state(tf)
    rows,polys = [],[]
    for X in (2.,5.):
        a,b,c,_,_ = coefficients(Hf,tau,X,Tf,order)
        s0,s1,s2 = a+b+c
        assert s2>0
        disc=s1*s1-4*s2*(s0-Sf)
        polys.append(dict(tau=tau,X=X,ell_floor=min_length,H=Hf,T_over_H=Tf,
                          required=Sf,s0=s0,s1=s1,s2=s2,discriminant=disc))
        for prep in PREPS:
            t = brentq(lambda t:fit(t)[0],lo,hi,xtol=1e-12)
            residual,p = fit(t)
            assert abs(residual)<1e-8
            n,H,ell,T,_ = state(t)
            K,chi = (HUBBLE/(C*sqrt(ell)))**2,HIGH*C/(2*ell**(1/6))
            assert (ell>=min_length)==(K<=.001 and chi<=1)
            rows.append(dict(tau=tau,X=X,prep=prep,gain=gain,C_Mpc=C,ell=ell,
                             H=H,pivot_N=n,T_over_H=T,initial_pL=X*H,K=K,chi=chi,
                             both=int(K<=.001 and chi<=1),**p))
    return rows,polys


def compare(rows,saved):
    for a,b in zip(rows,saved,strict=True):
        assert a.keys()==b.keys()
        for k,v in a.items():
            if k=='prep':
                assert v==b[k]
            else:
                assert isclose(v,float(b[k]),rel_tol=4e-6,abs_tol=1e-10),(k,v,b[k])


def verify(write):
    rows,polys=[],[]
    for tau in TAUS:
        vals,c = calculate(tau)
        rows.extend(vals)
        polys.extend(c)
        print(tau,vals[0]['gain'],[v['both'] for v in vals],flush=True)
    for tau in (.001,.00343,.01):
        alt,m = calculate(tau,'Radau',96)
        compare(alt,[r for r in rows if r['tau']==tau])
        compare(m,[r for r in polys if r['tau']==tau])
    for name,data in (('fits.csv',rows),('thresholds.csv',polys)):
        path = HERE/name
        if write:
            with path.open('w',newline='') as f:
                writer=csv.DictWriter(f,fieldnames=list(data[0]),lineterminator='\n')
                writer.writeheader()
                writer.writerows(data)
        with path.open(newline='') as f:
            compare(data,csv.DictReader(f))
    print('Verified',len(rows),'pivot calibrations and',len(polys),'boundary polynomials')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    verify(parser.parse_args().write)
