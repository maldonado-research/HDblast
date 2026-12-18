"""Floating-point cross-check using exact exterior and even spatial boundary data."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import numpy as np
from scipy.optimize import brentq
from residual import F, count


def match(j,E,n):
    h=np.diag([0.]+[2*j-0.125]*n)
    k=np.arange(1,n)
    h[k,k+1]=h[k+1,k]=-j
    d,V=np.linalg.eigh(h)
    outside=(V*np.sqrt(20*(6-E+d)))@V.T
    h[0,1]=h[1,0]=-1.
    a,U=np.linalg.eigh(h)
    q=np.sqrt(-20*(6-E+a)+0j)
    assert 0<q[0].real*9.7<np.pi
    matching=outside-(U*(q*np.tan(q*9.7/2)).real)@U.T
    return np.linalg.eigvalsh(matching)[0]


for energy,i in [('4.98',387784784446),('4.999',584425817208),('5',594981878656),
                 ('5.001',605559026689),('5.02',810616960797)]:
    assert count(F(energy),F(i,10**13),1)==1
    assert count(F(energy),F(i+1,10**13),-1)==0
    j0=i/1.e13
    for n in (10,24,50):
        a=brentq(match,j0-1.e-5,j0+1.e-5,args=(float(energy),n),xtol=5.e-16)
        assert abs(a-j0)<1.1e-13
        print(energy,n,a)
