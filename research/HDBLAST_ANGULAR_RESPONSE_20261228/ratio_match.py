"""Match the 4-to-3 ratio with a different reflection, then predict the 3.5-to-3 ratio."""
import sys
from pathlib import Path
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import finite
import finite_uniform

if not __debug__:
    raise SystemExit("Enable assertions")


def compare(n, uniform):
    law=finite.Material()
    def measure(k,eta):
        if uniform:
            h=finite_uniform.evolve(law,n,k,eta,1.e-12,end=.42)
            R,rho,mass=h[4],h[5],h[9]
        else:
            h=finite.run(n,k,eta,1.e-12,.42,5)
            R,rho,mass=h[:,2],h[:,3],h[:,10]
        assert R[0]<3<4<R[-1] and min(np.diff(R))>0
        assert max(abs(mass))<.0001
        a,b,c=CubicSpline(R,rho,extrapolate=False)([3,3.5,4])
        assert min(a,b,c)>0
        print('k, eta, density at 3, ratios at 3.5 and 4',k,eta,a,b/a,c/a,flush=True)
        return b/a,c/a
    ref=measure(200,.05)
    cache={}
    def diff(x):
        if x not in cache:
            cache[x]=measure(0,x)
        return cache[x][1]-ref[1]
    assert diff(.01)>0>diff(.025)
    eta=brentq(diff,.01,.025,xtol=2.e-10)
    assert abs(diff(eta))<2.e-10
    print('Grid, uniform, matched amplitude, fractional residual at 4, percent difference at 3.5',
          n,uniform,eta,diff(eta)/ref[1],100*(cache[eta][0]/ref[0]-1),flush=True)


if __name__=='__main__':
    for args in [(160,False),(320,False),(640,False),(320,True)]:
        compare(*args)
