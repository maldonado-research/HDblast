"""Tabulate the chart for the first pulse. The CSV contains the quadrature results."""
from math import pi
import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import CubicSpline
from history import HC, MPL
from inventory import pulse

def chart(rows,line):
    dt,t,c,d,E,_=pulse(line,'0-16384')
    beta=np.arange(1,161)/10
    frequencies=np.arange(0.,21001.,5.)
    def density(omega):
        x=dt*omega*.5
        s=np.sinc(x/pi)
        der=x*(-1/3+x*x*(1/30-x*x/840))
        np.divide(np.cos(x)-s,x,out=der,where=x>=.001)
        return abs(np.sum(dt*np.exp(-1j*omega*t)*(c*s+.5j*d*der)))**2/(pi*E)
    power=np.array([density(w) for w in frequencies])
    value=CubicSpline(frequencies,cumulative_simpson(power,x=frequencies,initial=0.))
    models=[]
    for row in rows:
        if row['case']!='0-16384' or row['n']!=7 or row['start']!=5:continue
        scale=(MPL*row['L_m']/HC)**(2/3)
        assert scale*beta[-1]<=frequencies[-1]
        fractions=value(beta*scale)
        assert abs(fractions[9]-row['retained'])<1.e-8
        result={k:row[k] for k in ('g','thermal','ns','r','K','Q')}
        models.append(dict(result,L=row['L_m'],kL=row['initial_kL'],fraction=fractions.tolist()))
    assert len(models)==8
    return dict(models=models,beta=beta.tolist())
