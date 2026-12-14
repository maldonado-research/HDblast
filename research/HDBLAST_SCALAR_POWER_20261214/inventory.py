"""Angular frequency content of the prescribed drive in proper model time."""
from math import pi, sqrt, log
import numpy as np
from scipy.special import roots_legendre
from scipy.optimize import brentq

def pulse(line,case):
    t,j=np.asarray(line.inputs[case]['incident']).T
    dt=np.diff(t)
    tbar=(t[1:]+t[:-1])/2
    central=(j[1:]+j[:-1])/2
    dj=np.diff(j)
    assert np.all(dt>0)
    energy=np.sum(dt*(central**2+dj**2/12))
    upper=np.sum(dt*(np.abs(central)+.25*np.abs(dj)))
    return dt,tbar,central,dj,energy,upper**2/(pi*energy)

def fraction(p,cutoff,order=64):
    """Inside the two-sided angular frequency band. Exact linear segment transforms."""
    if cutoff==0:
        return 0.
    dt,tbar,central,dj,energy,_=p
    nodes,weights=roots_legendre(order)
    total=0.
    for a,b in zip(nodes,weights):
        omega=(a+1)*cutoff*.5
        x=dt*omega*.5
        sinc=np.sinc(x/pi)
        der=np.where(x<1e-3,x*(-1/3+x*x*(1/30-x*x/840)),(np.cos(x)-sinc)/x)
        amp=np.sum(dt*np.exp(-1j*omega*tbar)*(central*sinc+.5j*dj*der))
        total+=b*abs(amp)**2
    return total*cutoff*.5/(pi*energy)

def resolve(c,line,case,length):
    p=pulse(line,case)
    scale=(length*c.MPL/c.HC)**(2/3)
    assert scale<12000
    retained=fraction(p,scale)
    assert abs(retained-fraction(p,scale,128))<1.e-10
    assert 0<retained<=min(1,scale*p[-1])
    return dict(case=case,L_m=length,M5L=scale,C=p[-1],retained_upper=min(1,scale*p[-1]),
                retained=retained)

def thresholds(c,line,case,H=.165,As=2.1e-9):
    p=pulse(line,case)
    out=[]
    for f in (.5,.9):
        omega=brentq(lambda w:fraction(p,w)-f,0.,10000.)
        assert abs(fraction(p,omega,128)-f)<1.e-10 and omega>f/p[-1]
        out.append(dict(case=case,fraction=f,analytic_min_omega=f/p[-1],
                        numerical_omega=omega,L_m=omega**1.5*c.HC/c.MPL,
                        trial_H=H,r_ceiling=2*H**2/(pi*pi*As*omega**3)))
    return out

if __name__=='__main__':
    import argparse
    from pathlib import Path
    from importlib.util import spec_from_file_location,module_from_spec
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("prior",type=Path,help="Directory of the shell spectrum calculation")
    args=ap.parse_args()
    spec=spec_from_file_location('dynamic',args.prior/'dynamic.py')
    dynamic=module_from_spec(spec)
    spec.loader.exec_module(dynamic)
    for case in ['0-16384','1-16384']:
        for row in thresholds(dynamic.c,dynamic.line,case):
            print(row)
        for length in (3.105379012e-31,4.916999974e-31,2.157253141e-30):
            print(resolve(dynamic.c,dynamic.line,case,length))
