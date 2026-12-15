"""Rational bounds for the signed sweep and three shared channels."""
import csv
from fractions import Fraction as F
from math import ceil
from pathlib import Path

N, qi = 160, 20
mu, g = F(1, 100), F(51, 10**8)
f, rho = F(157, 160), F(59, 100)
k2, k0 = 1-4*mu**2, F(99979, 100000)
b0, b1 = F(1477, 1000), F(1478, 1000)
spread, zmax = F(1, 10000), 16
here = Path(__file__).resolve().parent


def inputs():
    with (here.parent/'HDBLAST_SEQUENCE_20261215'/'late.csv').open() as stream:
        row, = [r for r in csv.DictReader(stream) if
                tuple(r[k] for k in ('case','drag','stretch','q0','start','model'))
                == ('0-16384','0.3','1','0.333333333333','20','sweep')]
    assert b0 < F(row['beta']) < b1
    assert 399 < qi**2*(1-F(row['hidden_start'])) < 400
    assert k0**2 < k2 < 1


def moments():
    for b in (53, 54):
        x = [F(j,b-1)-F(1,2) for j in range(b)]
        m1,m2,m3,m4,m5 = (sum(t**j for t in x)/b for j in range(1,6))
        assert m1 == m3 == m5 == 0
        assert m2 == F(b+1,12*(b-1)) and 4*m2 < rho**2
        assert 5*m4-9*m2**2 == -m2/(b-1)**2


def depletion():
    incoming = 1-f + 3*mu**2*spread*(zmax**2-1)/(2*N*k0*g*qi)
    assert incoming < F(25,1000)
    J = F(400)
    for i in range(252):
        t = 1+F(i,4)
        x = b1*J/(k2*qi*t)
        lam = 2*k0*F(95,100)/(3*qi)*(1+x/2)/(1+x+x**2/2)
        J = F(ceil(10**6*J/(1+lam/4)),10**6)
    assert t+F(1,4) == 64 and J < 111
    print("Incoming fraction ceiling and field bound", float(incoming), float(J))
    # |2 F_DB| <= 1 in each of three blocks. Use kappa^3 <= 1.
    capacity = F(2*(zmax**3-1),3)/(N*b0)
    scale = capacity*3*rho*mu/(2*g)
    assert scale/(2*qi) < 5013 and scale/3 < 66840
    assert 2*f*399 - 5013*spread*(zmax**2-1) > 400
    base = 2*f*(399-111)
    assert base - 165 > 400
    assert base - 5013*F(32,1000) > 400
    assert base - 66840*F(24,10000) > 400
    assert 10*399-(F(10**4-1,4)-9)/(3*b0) > 58**2
    print("Cohort input floor, loss coefficients",float(base), float(scale/(2*qi)), float(scale/3))


def all_shells():
    # asinh(kappa/(2 mu)) = log((1+kappa)/(2 mu)) < log(100) < 4.61
    x, p, s = F(461,100), F(1), F(1)
    for k in range(1,21):
        p *= x/k
        s += p
    assert s > 100
    assert (2*rho*mu**2/g)**2*x/(3*N*b0) < F(187,10)**2
    assert rho*k2*mu**2/(5*N*b0*g*qi) < F(49,10000)
    assert (2*f-1)*399 > 384


def momentum(a):
    # Integral over the first 16 shells in scale factor
    x = min(a,16)
    return 3*x**5-5*x**3+2 + 5*(x*x-1)*(a**3-x**3)


def exclusion(delta, a):
    """Return sufficient reasons why 99% cannot have occurred by this a."""
    assert 0 < delta < 2 and a >= 1
    reasons = []
    if F(49,10000)*delta*(3*a**5-5*a**3+2) <= 384:
        reasons.append("capacity")
    if F(187,10)*delta*(a**3-1) <= 384:
        reasons.append("energy")
    if delta <= spread:
        m = momentum(a) if a <= 10 else momentum(10)+F(20,58)*(momentum(a)-momentum(10))
        if F(49,10000)*delta*m <= 165:
            reasons.append("momentum")
        improved = a*a-1 if a <= 10 else 99+F(20,58)*(a*a-100)
        if delta*improved <= F(32,1000):
            reasons.append("early shells")
        if delta**2*a**3 <= F(24,10000)**2:
            reasons.append("first crossing")
    return reasons


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    inputs()
    moments()
    all_shells()
    depletion()
    with (here/'limits.csv').open() as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == 9
    for row in rows:
        d, a = F(row["spread"]), int(row["excluded_through"])
        assert exclusion(d,a) and not exclusion(d,a+1)
        assert row["test"] in exclusion(d,a)
        print(row["spread"], a, row["test"])
