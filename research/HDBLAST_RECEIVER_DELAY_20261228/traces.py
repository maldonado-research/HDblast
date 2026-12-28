"""Fixed R-dependent release curve reconstructed from the immediate B control."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from math import comb

table = Path(__file__).with_name('target.csv')


def training(z):
    r = z['R']
    nodes = np.linspace(3., 4.1, 111)
    assert r[0] < 3 < 4.1 < r[-1]
    trace = CubicSpline(r, r**4*z['rho'])(nodes)
    slopes = CubicSpline(r,z['usable']/z['k'])(nodes)
    return np.column_stack([nodes,trace,slopes])


class Target:
    def __init__(self, scale=1., filename=table):
        r,v,d = np.loadtxt(filename,skiprows=1,delimiter=',').T
        assert np.all(d>0) and scale>0
        # The three Bernstein coefficients of each quadratic derivative.
        assert min(3*np.diff(v)/np.diff(r)-d[:-1]-d[1:])>0
        self.fit=CubicHermiteSpline(r,scale*v,scale*d,extrapolate=False)
        self.last,self.slope=r[-1],scale*d[-1]
        self.q=scale*v[0]
        self.b=scale*(5*v[0]-d[0])
        assert self.b>0

    def __call__(self,r):
        """d(R^4 rho_target)/dR. Continue at constant slope after 4.1."""
        if r<3:
            x=r-2
            return x**4*(5*(self.q+self.b)-6*self.b*x)
        if r>self.last:
            return self.slope
        return float(self.fit(r,1))

    def primitive(self,r):
        if r<3:
            x=r-2
            return x**5*(self.q+self.b*(1-x))
        if r>self.last:
            return float(self.fit(self.last))+self.slope*(r-self.last)
        return float(self.fit(r))


def shape(r):
    return (1-(2/r)**4)**4


def integral(r):
    return sum(comb(4,j)*(-16)**j*(r**(1-4*j)-2.**(1-4*j))/(1-4*j)
               for j in range(5))
