"""Check the pair-energy tail coefficients and integrated helicity weights."""
import argparse
import csv
from math import exp, isclose, pi, sqrt
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

HERE = Path(__file__).resolve().parent
G, QI, MU = 5.1e-7, 20., .01
KAP = sqrt(1-4*MU**2)
COLUMNS = ('eta horizon window derivative curvature birth_density '
           'log_pair log_daughter tail_pair').split()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def check_angles():
    # Use the original angle formula without the reduced weights.
    x, w = leggauss(16)
    for P in (.37, .5, .68):
        for sigma in (.003, .4, 1., 4., 13.):
            k = sigma/2+P*(1+x)/2
            y = sigma+P-k
            ct = (P**2+y**2-k**2)/(2*P*y)
            assert np.max(np.abs(ct)) < 1
            for sign in (1, -1):
                angular = y*(1-sign*ct)/2
                weight = (sigma+(1-sign)*P)/4
                kmean = sigma/2+P*(3+sign)/6
                assert isclose(w @ angular/2,weight,rel_tol=2e-12)
                assert isclose(w @ (k*angular)/2,kmean*weight,rel_tol=2e-12)


def moments(window):
    # Time-domain derivative norms.
    x, tw = leggauss(48)
    a = pi*(1+x)
    if window=='hann':
        d1, d2 = pi*np.sin(a), 2*pi**2*np.cos(a)
        target = [pi**2/2, 2*pi**4]
        leading, degree, poles = 4*pi**2, 3, [2*pi]
    elif window=='odd':
        d1 = pi*(np.cos(a)-np.cos(2*a))
        d2 = 2*pi**2*(2*np.sin(2*a)-np.sin(a))
        target = [pi**2, 10*pi**4]
        leading, degree, poles = 24*pi**3, 4, [2*pi,4*pi]
    else:
        raise ValueError(window)
    # Independent positive-frequency integral of the squared Fourier transform.
    # Use panels ending at integer multiples of 2 pi. No nodes at removable poles.
    x, w = leggauss(20)
    n = 1024
    upper = 2*pi*n
    u = pi*(1+x[None,:]+2*np.arange(n)[:,None])
    amplitude = leading*np.sin(u/2)/u**degree
    correction = 1.
    for pole in poles:
        amplitude /= 1-(pole/u)**2
        correction /= (1-(pole/upper)**2)**2
    for power, deriv, exact in zip((1,2),(d1,d2),target,strict=True):
        assert isclose(tw @ deriv**2/2,exact,rel_tol=1e-13)
        integral = pi*np.sum(w*(amplitude*u**power)**2)
        exponent = 2*(degree-power)
        # Bound the high-frequency remainder via two integrations by parts.
        leading_tail = upper**(1-exponent)/(2*(exponent-1))
        error = exponent*upper**(-1-exponent)
        low = integral+leading**2*(leading_tail-error)
        high = integral+leading**2*(leading_tail+error)*correction
        assert low <= pi*exact*(1+1e-12) and high >= pi*exact*(1-1e-12)
        assert high-low < 2e-9*pi*exact
    return target


def main(source,write):
    check_angles()
    seed, = [r for r in read(source/'HDBLAST_SEQUENCE_20261215'/'late.csv')
             if (r['case'],r['stretch'],r['drag'],r['start'],r['model'],r['q0'])==
             ('0-16384','1','0.3','20','sweep','0.333333333333')]
    beta = float(seed['beta'])
    data = []
    checked = {key:moments(key) for key in ('hann','odd')}
    for row in read(source/'HDBLAST_PLASMA_20261215'/'duration.csv'):
        eta, T = float(row['eta']),float(row['horizon'])
        density = 2*KAP**3*G*QI*exp(2.5*T)/beta
        for window,(s1,s2) in checked.items():
            slope = eta*density*s1/2
            data.append([eta,T,window,s1,s2,density,slope,slope/2,eta*density*s2/2])
    assert len(data)==8
    path = HERE/'window.csv'
    if write:
        with path.open('w',newline='') as f:
            writer = csv.writer(f,lineterminator='\n')
            writer.writerow(COLUMNS)
            writer.writerows([[v if isinstance(v,str) else format(v,'.13g')
                               for v in row] for row in data])
    saved = read(path)
    assert list(saved[0])==COLUMNS
    for row,ref in zip(saved,data,strict=True):
        for key,x in zip(COLUMNS,ref,strict=True):
            if isinstance(x,str):
                assert row[key]==x
            else:
                assert isclose(float(row[key]),x,rel_tol=1e-11)
    print('Verified 8 UV coefficients, helicity moments and Fourier identities')


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    parser.add_argument('--source',type=Path,default=HERE.parent)
    args = parser.parse_args()
    main(args.source,args.write)
