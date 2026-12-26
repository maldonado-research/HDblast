"""Smooth variations of the emission angle with fixed emitted energy.
Run python3 -IB steer.py with NumPy and SciPy. See steer.md.
"""
from fractions import Fraction as R
from pathlib import Path
from math import acos, cos, degrees, exp, pi, sin, sqrt
import runpy

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

p = runpy.run_path(str(Path(__file__).with_name('polar.py')))
integrate = p['integrate']
corners = (.52,.60,.635,.697)
target = 1.0568242627433


def schedule(amplitude):
    assert 0 <= amplitude <= .01

    def shape(u):
        if u<=.52 or u>=.697:
            return 1.,0.
        if .60<=u<=.635:
            return 1.-amplitude,0.
        if u<.60:
            k = pi/.16
            x = (u-.52)*k
            h,dh = sin(x)**2,2*k*cos(x)*sin(x)
        else:
            k = pi/.124
            x = (u-.635)*k
            h,dh = cos(x)**2,-2*k*cos(x)*sin(x)
        return 1.-amplitude*h*h, -2*amplitude*h*dh
    return shape


def margins():
    # Outward rational bounds for all tested angles, including constant cosines.
    e, fe = R('1.8'),R('1.77')
    assert 1+e**2-8/e**2 > fe > R('1.33')**2
    assert 1+e**2 < R('2.06')**2
    g = 3*R('2.06')/e-e/R('2.06')
    F = R('.205')
    assert g < R('2.56') and g*g/32<F
    c,v,h = R('.95'),R('.87'),R('.18')
    assert e*e*(1-c*c)/fe < h
    assert 1-h*(1+1/e**2)>v**2
    assert 4*R('1.733')**2>12
    dc = R('.33')
    assert R('.01')*3*R('1.733')*R(22,7)/(4*R('.124')) < dc
    assert 2*F*h/(c*v**3)+e*dc/(R('1.33')*v**3)<R('.81')
    z = R('.406')
    assert 1+z**2-8*z**4>R('.947')
    assert 1+z**2<R(9,8)**2
    S = R(9,8)+R(32,9)*z**4
    assert 1-R('.947')/S**2 < R('.61')**2 < v**2
    # |g-16 Sigma| < 2.56 follows from 0 <= Sigma <= (2.06-1.33)/3.6.
    assert 16*(R('2.06')-R('1.33'))/(2*e) < 2*R('2.5')
    assert 3*R('2.05')/e-e/R('2.05') > R('2.5')
    limit = e/(6*R('1.33'))*(dc+R('.01')*(R('2.56')+2*e*F/R('1.33')))
    assert limit<R('.082') and F*(1+2*limit)<R('.239')


def material(delta):
    e,g,A = p['e'],p['g'],p['A']
    initial = p['label'](8.,1.)[1]
    shape = schedule(delta)

    def state(u):
        sigma = g/(8+(g/initial-8)*exp(g*u))
        B = A-2*e*sigma
        J = sigma*(g-8*sigma)
        c,dc = shape(u)
        V = (1-c)*e*J/(6*B)
        slope = e/(6*B)*(-dc-(1-c)*(g-16*sigma+2*e*J/B))
        return V,1+slope,J*abs(1+2*slope),J*slope

    # Numerical peaks on separate ramps, with endpoints explicitly included.
    def peak(i):
        best = max(state(u)[i] for u in corners)
        for left,right in zip(corners[:-1],corners[1:]):
            sol = minimize_scalar(lambda u:-state(u)[i],bounds=(left,right),method='bounded')
            assert sol.success
            best = max(best,-sol.fun)
        return best

    residual = quad(lambda u:state(u)[3],corners[0],corners[-1],
                    points=corners[1:-1],epsabs=1e-13)[0]
    assert abs(residual)<1e-12
    print('angle degrees, peak V, Tj/J requirement, peak |dp/du| on steering interval')
    print(degrees(acos(1-delta)),peak(0),peak(1),peak(2))


def study(n,step):
    ref = integrate(1.,n,step)[0]

    def trial(a):
        row,err = integrate(1.,n,step,True,False,schedule(a),corners)
        assert max(err)<1e-10 and row[0]==0 and row[10]>corners[-1]
        return row[-1]/ref[-1],row[-2]/ref[-2],row

    delta = brentq(lambda a:trial(a)[0]-target,0.,.01,xtol=1e-14)
    print('delta,flux ratio, closing density ratio, u and a and Y and m at opening and closing')
    results = []
    for a in (delta,.01):
        F,Rc,row = trial(a)
        print(*(f'{v:.14g}' for v in (a,F,Rc,row[5],*row[2:5],row[10],*row[7:10])))
        assert abs(F-(target if a==delta else 1.24009201647))<1e-8
        results.extend([a,F,Rc,*row])
    slopes = []
    for a in (2e-4,1e-4,5e-5):
        F,Rc,_ = trial(a)
        slopes.append((np.array([F,Rc])-1)/a)
    first = 2*slopes[1]-slopes[0]
    second = 2*slopes[2]-slopes[1]
    limit = (4*second-first)/3
    print('one-sided small-deficit slopes, first, second, extrapolated',first,second,limit)
    return np.array(results),limit


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    margins()
    low,sl = study(16,1/24)
    high,sh = study(32,1/48)
    print('maximum absolute change',max(abs(low-high)),max(abs(sl-sh)))
    assert max(abs(low-high))<1e-9 and max(abs(sl-sh))<1e-5
    material(high[0])
    material(.01)
