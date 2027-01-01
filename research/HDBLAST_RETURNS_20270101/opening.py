"""Numerical connection to the old wall, separate from the rational comparisons."""
import sys
from pathlib import Path
from math import exp, pi, sqrt

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent/'HDBLAST_RESERVOIR_20270101')]
from feedback import TAU, B, G, START, ELL, density, run
from retention import h0, h1, r0, r1, residual, b0, b1


def check(method):
    trajectory=[]
    _,status,err,events=run(TAU,tight=True,method=method,track=trajectory)
    assert err<1e-9 and status=='slow' and events['rad'][0]<START<events['cut'][0]
    n,H,_,m,phi,v,r,force=trajectory[-1](START)
    radius=2*exp(n)
    rho=density(phi,v,force,r)
    temperature=(180*r/(pi*pi*G))**.25*sqrt(ELL)
    assert ELL==4244281.461733577 and G==106.75 and TAU==.00343
    assert h0 < float(H) < h1 and r0 < float(r) <= float(rho) < r1
    assert 0<rho-r<float(residual) and radius>1.e26 and 0<m<1
    assert b0<float(B*temperature)<b1
    assert 399<temperature<temperature*(rho/r)**.25<399.5
    assert B*temperature*(rho/r)**.25 < float(b1)
    assert abs(H*H+radius**-2-rho*(2+rho)-m/radius**4)<2e-10
    print(method,'H, R, r, residual, TL, beta TL')
    print(*map(float,(H,radius,r,rho-r,temperature,B*temperature)))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check('LSODA')
    check('Radau')
