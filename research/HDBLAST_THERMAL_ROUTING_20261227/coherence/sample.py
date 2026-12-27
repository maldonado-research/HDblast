"""Independent discrete thermal sum using open-row scattering amplitudes."""
from math import ceil, sqrt
import numpy as np

if not __debug__:
    raise SystemExit("Enable assertions")


def evaluate(theta, q, cap):
    freq = 1/(1.8*q**(1/3))
    n = np.arange(2, ceil(cap*theta/freq)+2)
    w = freq*np.sqrt(n*n-1)
    w = w[w<=cap*theta]
    n = n[:w.size]
    p = (n*w)**2/np.expm1(w/theta)
    p = p/p.sum()
    # Open row followed by the geometric feedback series.
    c, d = 11/(5*sqrt(5)), 2/(5*sqrt(5))
    z = .9999*np.exp(-2e-10j*w)
    waves=[]
    storage=np.zeros_like(w)
    for T in (.00016,.00032):
        H=1/(1+2j*T*(w-1000))
        reflection=c*(1-.4*H)-.8*d*H
        incoming=d/(1-c*z*reflection)
        out=d*(1+4*H)*incoming
        dump=-c+d*z*reflection*incoming
        returned=abs(reflection*incoming)**2
        residual=1-abs(out)**2-abs(dump)**2-(1-.9999**2)*returned
        assert np.max(abs(residual))<1e-12
        storage += .5*(.8*T*abs(H*incoming)**2+2e-10*returned)
        waves.append(out)
    a,b=waves
    return np.array([p@u for u in (abs(a)**2-abs(b)**2,
                                   abs(a+b)**2/4,abs(a-b)**2/4,storage,
                                   abs(a*b)**2)])


if __name__=="__main__":
    print("q, temperature, efficiency difference, sum port, difference port, stored energy per input, cascade")
    for direction in (1.e-8,1.e-6):
        for temp in (680000,780000,790000,1350000,1410000):
            x=evaluate(temp,direction,36)
            y=evaluate(temp,direction,48)
            assert np.max(abs(x-y))<1e-11
            if temp==680000:assert y[0]<-.00003
            if temp==1350000:assert y[0]>.00015
            assert y[1]>.9916 and y[2]<.000021 and y[3]<1.23e-8 and y[4]>.98329
            print("%g %d"%(direction,temp),*(f"{v:.10g}" for v in y))
