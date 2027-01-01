"""Uncertainty witness and a two-mode Gaussian completion of the surrogate."""
from pathlib import Path
from math import exp, log, isclose, sqrt, pi
import csv
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/'HDBLAST_COUPLING_20270101'
sys.path[:0] = [str(HERE), str(SOURCE)]
from experiment import run, theta, TARGET, KSTAR, HUBBLE, HIGH, KLIM
from spectator import transfer
from check_state import check_state


def matrices(H, tau, x, temp, strength=1.):
    q, g, d = .05/H, 10/H, H*tau
    J = np.array([[0.,1.],[-1.,0.]])
    if d:
        a, b = 1.5-1/d, g/d
        A = np.array([[1.5,1,0,0], [-x*x,-1.5-q,1,0], [0,-b,a,0], [1,0,0,a]])
        omega = np.kron(np.eye(2),J)
        e, p, m, aux = np.eye(4)
        t = e+(2*a/b)*aux
    else:
        A = np.array([[1.5,1], [-x*x,-1.5-q-g]])
        omega = J
        e, p = np.eye(2)
        t, m, b = e, p, g
    hot = sqrt(q/(4*temp))*e-1j*sqrt(4*q*temp)*p
    other = sqrt(strength)*t-1j*b/sqrt(strength)*m
    gram = np.outer(hot,hot.conj()) + np.outer(other,other.conj())
    D = (q/(4*temp)*np.outer(e,e)+4*q*temp*np.outer(p,p)
         +strength*np.outer(t,t)+b*b/strength*np.outer(m,m))
    assert np.allclose(D-1j*(A@omega+omega@A.T),gram,rtol=2e-13,atol=1e-12)
    return A, D


def witness(H,tau,X,temp):
    """Original classical covariance in coordinates normalized by x**1.5."""
    A, _ = matrices(H,tau,X,temp)
    A = A[:3,:3].copy()
    size = len(A)
    initial = np.zeros_like(A)
    initial[:2,:2] = np.array([[1+X*X,-X*X],[-X*X,X**4]]) / X**3

    def rhs(u,v):
        A[1,0] = -X**2*exp(-2*u)
        half = A@v.reshape(size,size)
        full = half + half.T
        full[1,1] += 4*(.05/H)*temp
        return full.ravel()

    sol = solve_ivp(rhs,(0.,.05),initial.ravel(),method='Radau',
                    rtol=3e-10, atol=1e-12)
    assert sol.success
    return np.linalg.det(sol.y[:,-1].reshape(size,size)[:2,:2])


def power(H,tau,X,temp,strength=1.):
    """Late variance, classical result, best constant strength and family minimum."""
    q, g, d = .05/H, 10/H, H*tau
    a, b = [1.], [1/(3+q+g)]
    c = b.copy()
    for n in range(2,62,2):
        a.append(-X*X*b[-1]/n)
        b.append(a[-1]/(3+q+n+g/(1+n*d)))
        c.append(b[-1]/(1+n*d))
    assert abs(a[-1])<1e-30
    i = np.arange(len(a))
    gram = X**3/(3+2*(i[:,None]+i[None,:]))
    IA, IC = a@gram@a, c@gram@c
    seed, kick = transfer(H,tau,X)
    original = seed+kick*temp
    fixed = original+(q/(4*temp))*IA+X**3*(d*sum(c))**2
    best = g*sqrt(IC/IA)
    val = fixed+strength*IA+g*g*IC/strength
    floor = fixed+2*g*sqrt(IA*IC)
    assert val+1e-12 >= floor
    return val, original, best, floor


def new_fit(segment,left,right,tau,X,C):
    def trial(t):
        n,H,_,_,_,v,r,_ = segment(t)
        ell = (2*exp(n)*H/(KSTAR*C))**2
        temp = theta(r)*sqrt(ell)/H
        s = power(H,tau,X,temp)[0]
        return log(s*H**4/(24*pi*pi*v*v*ell*ell*TARGET)),ell,temp,H,s

    t = brentq(lambda t:trial(t)[0],left,right,xtol=1e-12)
    delta,ell,temp,H,s = trial(t)
    assert abs(delta)<1e-8
    K,chi = (HUBBLE/(C*sqrt(ell)))**2, HIGH*C/(2*ell**(1/6))
    matrices(H,tau,X,temp)
    return dict(ell=ell,K=K,chi=chi,both=int(K<=KLIM and chi<=1),
                T_over_H=temp,pL=X*H,variance=s)


def compute():
    rows = []
    with (SOURCE/'scales.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            tau,X = float(row['tau']),float(row['X'])
            if X==0:
                track = []
                gain,status,err,out = run(tau,tight=True,method='LSODA',track=track)
                assert status=='slow' and err<5e-10
                active = tau
                continue
            assert tau==active
            H,temp,C = float(row['initial_pL'])/X,float(row['T_over_H']),float(row['C_Mpc'])
            det = witness(H,tau,X,temp)
            backward = check_state(H,tau,X,temp,fine=True)
            assert 0<det<1 and abs(det-backward)<2e-9
            val,original,best,floor = power(H,tau,X,temp)
            assert isclose(power(H,tau,X,temp,best)[0],floor)
            assert isclose(original,float(row['seed'])+float(row['thermal']))
            fit = new_fit(track[-1],max(out['off'][0],out['turn'][0])+.05,
                          out['end'][0],tau,X,C)
            print(tau,X,det,original,val,fit['both'],flush=True)
            rows.append(dict(tau=tau,X=X,original_det=det,original_both=int(row['both']),
                             original_S=original,corrected_fixed_S=val,
                             best_strength=best,min_fixed_S=floor,**fit))
    return rows


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    rows = compute()
    assert len(rows)==32
    path = HERE/'state.csv'
    if sys.argv[1:]==['--write']:
        with path.open('w',newline='') as f:
            w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    with path.open(newline='') as f:
        for actual, saved in zip(rows,csv.DictReader(f),strict=True):
            assert actual.keys()==saved.keys()
            for key, x in actual.items():
                assert isclose(x,float(saved[key]),rel_tol=3e-6,abs_tol=1e-11),key
    print('All 32 finite preparations checked')
