"""Check a determinant-preserving change of the prepared spectator covariance."""
import sys
from math import log, isclose, sinh
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from math import exp, sqrt, pi
from scipy.optimize import brentq
from experiment import run, geometry, transfer, KSTAR, theta, TARGET

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    tau, X = .00343, 2.
    track = []
    _, _, _, out = run(tau, tight=True, method='Radau', track=track)
    segment = track[-1]
    row = next(r for r in geometry(tau,out,segment) if r['X']==X)
    ell, a = row['ell_floor'], row['floor_seed_multiplier']

    def gap(t):
        n,H = segment(t)[:2]
        return 2*exp(n)*H-KSTAR*row['C_Mpc']*sqrt(ell)

    t = brentq(gap,out['turn'][0],out['end'][0])
    _,H,_,_,_,v,r,_ = segment(t)
    w = np.array(transfer(H,tau,X,projection=True))
    P = np.array([[1+X*X, -X*X],[-X*X, X**4]])
    L = np.linalg.cholesky(P)
    u = L.T@w
    u /= np.linalg.norm(u)
    projector = np.outer(u,u)
    change = sqrt(a)*projector+(np.eye(2)-projector)/sqrt(a)
    new = L@change@change.T@L.T
    seed, kick = transfer(H,tau,X)
    assert isclose(w@P@w, seed) and isclose(np.linalg.det(change),1.)
    assert isclose(np.linalg.det(new),X**6) and np.linalg.eigvalsh(new)[0]>0
    assert isclose(w@new@w,a*seed)
    total = H**4*(w@new@w+kick*theta(r)*sqrt(ell)/H)/(24*pi*pi*v*v*ell**2)
    assert isclose(total, TARGET) and abs(a-.27198217)<1e-6
    squeeze = -.5*log(a)
    print('seed ratio, orthogonal ratio, squeeze, occupation',a,1/a,squeeze,sinh(squeeze)**2)
    print('covariances',P,new,'floor power',total)
