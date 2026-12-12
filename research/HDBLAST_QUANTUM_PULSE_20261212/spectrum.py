"""Final pair number and energy in an external temporal Sauter electric field."""
from functools import lru_cache
import json
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import brentq
from scipy.special import roots_legendre, roots_laguerre, zeta

ROOT = Path(__file__).resolve().parent
Q = .303
L = 50.e-6/1.973269804e-16
E0 = sqrt(6)*2.435e18/L*sqrt(2.e-25)
OMEGA = sqrt(Q*E0)
MU = .000511/OMEGA
GRID = (.0001, .01, .05, .1, .25, .5, .7, 1., 2., 3., 5., 8., 10., 15., 18., 19.,
        19.02, 20., 24., 32., 50., 100., 1000., 10000.)


def need(ok, *args):
    if not ok:
        raise AssertionError(args)


@lru_cache(maxsize=None)
def nodes(n):
    x, w = roots_legendre(n)
    return (x+1)/2, w/2


def one(x):
    return -np.expm1(-x)


def spectrum(T, n=160, ymax=10):
    """Use P=(w+ + w-)/2, z=(w+ - w-)/(2T), y=T(P-T)."""
    y0 = T*MU**2/(sqrt(T*T+MU**2)+T)
    x, weights = nodes(n)
    offset = (ymax-y0)*x[:, None]**2
    y = y0 + offset
    p = T + y/T
    # d = P²−T². The factored difference d−mu² avoids a loss at the vertex.
    d = y*(2+y/T**2)
    zmax = np.sqrt(offset*(2+(y+y0)/T**2)/d)
    z = zmax*x
    plus = T**2*(1+z)
    minus = T**2*(1-z)
    f = np.exp(-2*pi*y)*one(2*pi*plus)*one(2*pi*minus)/(
        one(2*pi*(plus+y))*one(2*pi*(minus+y)))
    need(np.all((0 <= f) & (f <= 1)), 'fermionic occupation', T)
    jac = (d+T*T*(1-z*z)) * 4*(ymax-y0)*x[:, None]*zmax/T
    terms = weights[:, None]*weights*jac*f
    return float(terms.sum()/(2*pi**2)), float(2*Q**2/pi**2*(terms*p).sum())


def direct(T, n=320):
    """Independent finite-box integration in (u,k) using the even k combination."""
    x, w = nodes(n)
    upper = 12/T+6
    u = upper*x[:,None]
    k = (T+upper)*x
    a = np.hypot(np.hypot(MU,u), k+T)
    b = np.hypot(np.hypot(MU,u), k-T)
    def logsinh(v):
        return v+np.log(-np.expm1(-2*v))-np.log(2)
    f = np.exp(logsinh(pi*T*(T+(a-b)/2))+logsinh(pi*T*(T-(a-b)/2))
               -logsinh(pi*T*a)-logsinh(pi*T*b))
    terms = w[:,None]*w*upper*(T+upper)*u*f*2
    return float(terms.sum()/(2*pi**2)),float(Q**2/pi**2*(terms*(a+b)).sum())


def local(T, n=160):
    """Locally constant occupations, followed by acceleration to the same out state."""
    x, w = nodes(n)
    r, weight = roots_laguerre(n)
    strength = 1-x**2
    u2 = r[:,None]*strength/pi
    terms = (T*strength/pi)*np.exp(-pi*MU**2/strength)*w*weight[:,None]
    energy = (np.sqrt(MU**2+u2+T**2*(1+x)**2)+np.sqrt(MU**2+u2+T**2*(1-x)**2))/2
    return float(terms.sum()/(2*pi**2)),float(2*Q**2/pi**2*(terms*energy).sum())


def relative(a,b):
    return float(np.max(np.abs(np.array(a)/np.array(b)-1)))


def compute():
    need(.286<MU<.287 and OMEGA>1/560,'scale')
    small = float(4*Q**2*zeta(3)/pi**4)
    x, w = nodes(240)
    large = float(2*Q**2/pi**3*np.sum(w*(1-x*x)*np.exp(-pi*MU**2/(1-x*x))))
    cross = brentq(lambda t:spectrum(t)[1]-1,15,22,xtol=1e-11)
    rows=[]
    for t in GRID:
        exact = spectrum(t)
        lc = local(t)
        row = dict(T=t,pair_number=exact[0],energy=exact[1],local_number=lc[0],
                   local_energy=lc[1],rest_only=4*Q**2*MU*exact[0],
                   ohmic=8*400000*t/(3*4.69*L*OMEGA),
                   quadrature_change=relative(spectrum(t,260,14),exact),
                   local_change=relative(local(t,256),lc))
        if .01<=t<=32:
            row['box_change']=relative(direct(t),exact)
        rows.append(row)
    checks={key:max(r[key] for r in rows if key in r)
            for key in ('quadrature_change','box_change','local_change')}
    checks.update(short_limit_relative=abs(rows[0]['energy']/small-1),
                  long_limit_relative=abs(rows[-1]['energy']/(large*GRID[-1]**2)-1))
    return dict(E0_GeV2=E0,omega_GeV=OMEGA,mu=MU,short_limit=small,long_coefficient=large,
                peak_equality_sample=cross,checks=checks,rows=rows)


if __name__=='__main__':
    report=compute()
    print(json.dumps({k:v for k,v in report.items() if k!='rows'},indent=2))
    print('T   R   R_local   R_Ohm   n/n_local   box difference (nan if omitted)')
    for r in report['rows']:
        print('%8g %12.7g %12.7g %12.7g %12.5g %12.5g' % (
              r['T'],r['energy'],r['local_energy'],r['ohmic'],r['pair_number']/r['local_number'],r.get('box_change',float('nan'))))
    ref=ROOT/'spectrum.json'
    if sys.argv[1:]==['--write']:
        ref.write_text(json.dumps(report,indent=2)+'\n')
    elif len(sys.argv)==1:
        expected=json.loads(ref.read_text())
        need(report.keys()==expected.keys() and len(report['rows'])==len(GRID),'record layout')
        for key in report.keys()-{'checks','rows'}:
            need(relative(report[key],expected[key])<1e-10,key)
        need(18.97<report['peak_equality_sample']<18.974,'peak root')
        for r,s in zip(report['rows'],expected['rows']):
            need(r.keys()==s.keys() and r['T']==s['T'],'row')
            for key in r.keys()-{'box_change','quadrature_change','local_change'}:
                need(relative(r[key],s[key])<1e-8,(key,s['T']))
            need(r['energy']>10.5*r['ohmic'],'comparison')
        for key,tol in [('quadrature_change',2e-9),('local_change',2e-9),('box_change',1e-7),
                        ('short_limit_relative',1e-7),('long_limit_relative',1e-7)]:
            need(report['checks'][key]<tol,key)
        print('Checked both integrals against all stored widths.')
    else:
        raise SystemExit('usage: spectrum.py [--write]')
