"""Recalibrate a constant-drag comparison at a revised noise temperature."""
from math import exp, log, pi, sqrt
from pathlib import Path
import sys
import csv
from scipy.optimize import brentq
import exit_test
import hierarchy, persistence

PREV=Path(__file__).resolve().parent.parent/'HDBLAST_SCALAR_POWER_20261214'
sys.path.insert(0,str(PREV))
from history import History, MPL, HC, PIVOT, TARGET, hubble
import match, inventory, power, newton


def read(table):
    with (PREV/(table+'.csv')).open() as f:
        for r in csv.DictReader(f):
            yield {k:(v if k=='case' else float(v)) for k,v in r.items()}


def histories():
    for table in ('match','retimed'):
        for row in read(table):
            if row['n']!=7 or row['m']!=.02:
                continue
            if table=='match' and row['case']!='0-16384':
                continue
            yield History(row)


def pivot(B, length, visible):
    k=PIVOT*visible**.25
    mode=B.logk(length,k)
    time=B.clock(mode,1)
    z,u,w,_=B.state(time)
    H=hubble(z,u,w)
    ell=MPL*length/HC
    Q=B.g/(3*H)
    J=4*w*ell**2/(pi*H)**4
    W=ell**(2/3)
    # Largest T compatible with the pivot energy and the independent-sector cuts.
    X,t,C,kL,FL=hierarchy.frontier(H,Q,W,J,False)
    ratio=(exit_test.CREF*hierarchy.density(t)/C)**.25
    return dict(X=X,t=t,C=C,kL=kL,FL=FL,ratio=ratio,Q=Q,W=W,
                supply=B.g*u*u/(w*H),alpha=1/(2*pi*X))


def mode_power(B,L,visible,entry,ratio,v=0.,check=False):
    k=PIVOT*visible**.25*exp(v)
    mode=B.logk(L,k)
    if entry=='unit':
        ti=brentq(lambda t:B.state(t)[3]-mode,0,B.end)
        start=1/hubble(*B.state(ti)[:3])
    else:
        start=5.
    d=power.kernel(B,L,k,start,strict=check)
    if check:
        other=newton.check(B,L,start=start,k_mpc=k)
        for term in ('vacuum','kicks'):
            assert abs(d[term]/other[term]-1)<2e-8
        if entry=='unit':
            assert abs(d['initial_kL']-1)<1e-10
    return d['vacuum']+ratio*d['kicks'], d


def solve(B, entry, delta=.2):
    beta=exit_test.threshold(delta)
    vis=1-beta
    s=B.row.get('stretch',1)
    case=B.row['case']
    def ratio_at(L):
        p=pivot(B,L,vis)
        return mode_power(B,L,vis,entry,p['ratio'])[0]/TARGET
    L=exp(brentq(lambda v: log(ratio_at(exp(v))),log(1e-32),log(1.e-29),xtol=2e-10))
    p=pivot(B,L,vis)
    A,d=mode_power(B,L,vis,entry,p['ratio'],check=True)
    assert abs(A/TARGET-1)<2e-7 and abs(p['X']/d['T_over_H']/p['ratio']-1)<1e-10
    def tilt(h):
        def evaluate(v):
            return mode_power(B,L,vis,entry,p['ratio'],v,check=True)[0]
        return 1+log(evaluate(h)/evaluate(-h))/(2*h)
    ns=tilt(.05)
    assert abs(ns-tilt(.025))<1e-5
    pulse=inventory.pulse(match.line,case)
    fraction=inventory.fraction(pulse,p['W']*s,128)
    assert abs(fraction-inventory.fraction(pulse,p['W']*s,64))<1e-9
    limit=next(r['L_m'] for r in read('thresholds') if r['case']==case and r['fraction']==.9)/s**1.5
    assert (fraction<.9)==(L<limit)
    assert d['remaining']>45 and d['initial_kL']<1.00001
    return dict(case=case,stretch=s,g=B.g,start=entry,delta=delta,L_m=L,K=B.K(L)/sqrt(vis),
                As=A,ns=ns,r=d['tensor']/A,band=fraction,entry_p_over_T=d['initial_k_over_T']/p['ratio'],
                vac_frac=d['vacuum']/A,L90=limit,at90=ratio_at(limit)) | p | persistence.test(
                    B, B.clock(B.logk(L,PIVOT*vis**.25),1), p["t"])


def run():
    curves=[]
    spectra=[]
    for B in histories():
        if 'stretch' not in B.row:
            curves.extend(exit_test.switch(B))
        for entry in ('x5','unit'):
            row=solve(B,entry)
            spectra.append(row)
            print('Pivot',row['case'],row['stretch'],row['g'],entry,row['X'],row['band'],flush=True)
    return curves,spectra
