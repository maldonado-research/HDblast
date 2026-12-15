"""A separate late-time control with a Pauli-limited, expanding resonance shell."""
import argparse
import csv
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / 'HDBLAST_CROSSING_20261215' / 'crossings.csv'
M = 2.435e18
N = 160
G = 5.1e-7
H = np.sqrt(8*np.pi*G/N)
NU = 4/7 * 10.75 * (10.75/106.75)**(1/3)
CHOICES = (20, 50, 100)
MODELS = ('sweep', 'dephased', 'dilute')
STOP = .01
PI = np.pi


def check(condition, message):
    if not np.all(condition):
        raise ValueError(message)


def solve(rhs, end, start, step=.15, integrator='DOP853', tol=2e-12):
    shape = start.shape
    sol = solve_ivp(lambda t,z: rhs(t,z.reshape(shape)).ravel(),
                    [0., end], start.ravel(), rtol=tol, atol=tol*.01,
                    method=integrator, dense_output=True, max_step=step)
    check(sol.success,sol.message)
    return lambda t: sol.sol(t).reshape(shape)


def dust_seed(u, w):
    # First to 65th zero without particle production, using field phase.
    def phase(theta, z):
        n, J = z
        y = np.sqrt(np.exp(-3*n)*J + w*np.exp(-4*n))
        dn = y/(1+1.5*y*np.sin(2*theta))
        return np.stack((dn,-3*J*np.cos(2*theta)*dn))
    z = np.stack([np.zeros_like(u),u*u])
    end = 64*PI
    n, J = solve(phase, end, z)(end)
    # Integrate instead on the proper-time axis and locate each return.
    def time(t, z):
        s, v, a = z
        y = np.sqrt(v*v+s*s+w/a**4)
        return np.stack([v,-s-3*y*v,y*a])
    ini = np.stack([np.zeros_like(u),u,np.ones_like(u)])
    path = solve(time, end+1., ini, .17)
    errors = []
    for k in range(len(u)):
        t = brentq(lambda t:path(t)[0,k],end-1.,end+1.)
        _, v, a = path(t)[:,k]
        check(v>0,'return velocity')
        errors.extend([abs(J[k]/(a**3*v*v)-1),abs(n[k]-np.log(a))])
    check(max(errors)<1.e-8,'65th crossing')
    print('65th zero, phase vs time',max(errors))
    return n, J


def efficiency(tau, model):
    if model=='dilute':
        return np.ones_like(tau)
    d = tau if model=='sweep' else 2*tau
    return -np.expm1(-d)/d


def evolve(model, start, beta, hidden):
    # Clock t = ln(H_i/H), state ln(scalar fraction), ln(a/a_i).
    ini = np.stack((np.log1p(-hidden), np.zeros_like(hidden)))
    def rhs(t, z):
        q = start*np.exp(-t)
        omega = np.exp(z[0])
        rate = efficiency(beta*q*omega,model)/q
        dn = 2/(4-omega)
        return np.stack((dn*(1-omega-rate),dn))
    end = np.log(start/STOP)
    path = solve(rhs, end, ini, step=.10)
    om1, n1 = path(np.log(start))
    om1 = np.exp(om1)
    tau = beta*om1
    shell1 = 4*beta*(1-om1-hidden*start**2*np.exp(-4*n1))
    # First equality. At the crossing the transfer rate per field energy
    # exceeds 1/2 and continues increasing, precluding an upward recrossing.
    equal = np.array([start*np.exp(-brentq(lambda t:path(t)[0,j]+np.log(2.),0.,end))
                      for j in range(len(hidden))])
    equal_max = 1/np.sqrt(2*beta*(1-2*hidden))
    omf, nf = path(end)
    omf = np.exp(omf)
    qf = np.exp(4*nf-2*end)  # a^4 total in units of initial total
    ratef = efficiency(beta*STOP*omf,model)/STOP
    check((omf>0)&(omf<1.e-18)&(ratef>99.),'late tail')
    tail = omf/(ratef-1)
    check((om1>0)&(om1<1)&(shell1>0),'unit Hubble ratio')
    check(qf>1,'trace work')
    # Check with independent state variables, clock ln(a/a_i) and RK45.
    # E_i and densities below are fractions of the initial total.
    def alternate(n,z):
        column = np.exp(n+z[0])
        rad = z[1]
        q = start*np.exp(-2*n)*np.sqrt(column+rad+hidden)
        dep = beta*q*column/(column+rad+hidden)
        if model=='dilute':
            rate = 1/q
            return np.stack((-rate,rate*column))
        deposited = -np.expm1(-dep) if model=='sweep' else -np.expm1(-2*dep)/2
        rad_slope = deposited*np.exp(4*n)/(start**2*beta)
        return np.stack([-rad_slope/column,rad_slope])
    alt = solve(alternate,max(nf),ini,.03,'RK45',2.e-11)
    error = 0.
    for ns, q, om in [(n1,1.,om1),(nf,STOP,omf)]:
        for j,n in enumerate(ns):
            l, gas = alt(n)[:,j]
            total = np.exp(n+l)+gas+hidden[j]
            error = max(error,abs(start*np.sqrt(total)*np.exp(-2*n)/q-1),
                        abs(np.log(om[j])-(n+l-np.log(total))))
    check(error<2.e-8,'second solver')
    if model!='dilute':
        check((shell1<1.)&(equal<equal_max),'Pauli limit')
    return dict(omega_one=om1, tau_one=tau, rate_ratio=efficiency(tau,model),
                capacity_one=shell1, equality_H=equal, equality_limit=equal_max,
                n_cut=nf, scalar_cut=omf, log_tail_max=tail,
                total_cut=qf, delta_projection=NU*hidden/(qf-hidden)), error


def calculate():
    with SOURCE.open() as f:
        states = [r for r in csv.DictReader(f) if float(r['drag'])==.3]
    check(len(states)==40,'strong histories')
    u,w,m = [np.array([float(r[k]) for r in states]) for k in ('U_star','hidden','mass_GeV')]
    n65, J = dust_seed(u,w)
    b = N/(24*PI**2)*(m/M)**2
    beta = G**2/b
    mu = H*np.sqrt(6)*M/m
    check(abs(beta/(PI*mu**2*G/2)-1)<1.e-12,'width normalization')
    rows = []
    errors = []
    for start in CHOICES:
        yi = G*start
        ni = np.array([brentq(lambda n: j*np.exp(-3*n)+q*np.exp(-4*n)-yi**2,n0,30)
                       for j,q,n0 in zip(J,w,n65,strict=True)])
        hidden = w*np.exp(-4*ni)/yi**2
        check(abs(J*np.exp(-3*ni)/yi**2+hidden-1)<2e-11,'dust match')
        mass = mu*yi*np.sqrt(1-hidden)
        check((mass<.07)&(ni>n65),'switch')
        ceiling = 1/(beta*start**2)
        min_gas = np.expm1(4/3*np.log1p(3*(1-hidden)/ceiling))*ceiling/4
        limit = NU*hidden/min_gas
        common = dict(n65=n65, dust65=J, n_start=ni, hidden_start=hidden,
                      mass_start=mass, beta=beta, delta_limit=limit)
        for model in MODELS:
            values,err = evolve(model,start,beta,hidden)
            errors.append(err)
            if model!='dilute':
                check(values['delta_projection']<limit,'integral bound')
            else:
                check(values['capacity_one']>1.93,'dilute overfill')
            if model=='sweep':
                check((values['tau_one']>1.2671)&(values['tau_one']<1.2673),
                      'spinor benchmark')
                check((values['delta_projection']>7.69e-5)&
                      (values['delta_projection']<8.54e-5),'sweep output')
            for j,r in enumerate(states):
                row = dict(case=r['case'],stretch=r['stretch'],drag=r['drag'],
                           q0=r['q0'],start=start,model=model)
                row.update({k:v[j] for k,v in (common|values).items()})
                rows.append(row)
    print('Late replay max H ratio or log-fraction error',max(errors))
    check(len(rows)==360,'late size')
    return rows


def main(write):
    rows = calculate()
    path = ROOT/'late.csv'
    if write:
        with path.open('w',newline='') as f:
            out = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            out.writeheader()
            for r in rows:
                out.writerow({k:format(v,'.14g') if isinstance(v,float) else v for k,v in r.items()})
    with path.open() as f:
        for ref,actual in zip(csv.DictReader(f),rows,strict=True):
            check(list(ref)==list(actual),'late columns')
            for k,val in actual.items():
                ok = (abs(float(ref[k])/val-1)<5e-8 if isinstance(val,float)
                      else ref[k]==str(val))
                check(ok,(k,ref[k],val))
    print('Verified',len(rows),'late rows',flush=True)
    subprocess.run([sys.executable,'-I','-B',str(ROOT/'late_probe.py')], check=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    main(parser.parse_args().write)
