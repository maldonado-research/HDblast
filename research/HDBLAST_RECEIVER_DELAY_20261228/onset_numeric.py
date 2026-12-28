"""Check the early expansion of a finite source against the local launch theorem."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from delay import run

if not __debug__:
    raise SystemExit('Enable assertions')


def coefficient(h,temporal,count):
    r,t=h['R'][1:count+1],h['tau'][1:count+1]
    k=h['k'][1:count+1].copy()
    if temporal:
        k-=h['k_error'][1:count+1]
    vac=np.sqrt((9/8)**2-1-1/r**2+8/r**4)
    z=(vac-k)/t**3
    return np.polynomial.Polynomial.fit(t,z,count-1)(0.)


for n in (160,320,640):
    for k,eta,seed,expected in [(0,.00175,3.16e-9,.3870219872),(200,.05,1.e-12,.3876747109)]:
        for g,f,rate,cap in [(0.,0.,0.,None),(15.,1.,3.,.5)]:
            h=run(n,k,eta,seed,g,f,rate,cap,end=.01,samples=4)
            vals=np.array([[coefficient(h,temporal,j) for j in (4,5,6)]
                           for temporal in (True,False)])
            print('cells, material, gamma, expected, temporal K, algebraic K',
                  n,k,g,expected,*vals.ravel().tolist(),flush=True)
            assert np.max(abs(vals[0]-expected)) < 2.e-5
            assert np.max(abs(vals[1]-expected)) < .001
            # Use the energy in both stores and the radiation, without the mass constraint.
            r=h['R'][1:7]
            t=h['tau'][1:7]
            total=h['rho'][1:7]+(h['X_energy'][1:7]+h['reserve'][1:7])/r**3
            uptake=np.polynomial.Polynomial.fit(t,total/t**3,5)(0.)
            predicted=expected*(1-eta**2)/(1+eta**2)
            print('Uptake prediction, estimate and difference',predicted,uptake,uptake-predicted)
            assert abs(uptake-predicted)<2.e-5
