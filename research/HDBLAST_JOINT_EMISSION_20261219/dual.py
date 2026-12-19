"""Independent continuum calculation. Integrate the allowed spectrum at each angle.

Standard library. Use the dimensionless radial deficit d=1-cos(theta).
Above the unconstrained entropy ratio solve r(x) >= a+b*d by bisection.
"""
from math import exp, expm1, log, sqrt, pi
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Enable assertions")
model = run_path(str(Path(__file__).with_name("radial.py")))
rule, zeta, j = (model[k] for k in ("rule","Z","j"))
sky = 8*zeta/(3*pi*pi*j)
demand = .01
energy_nodes = list(rule(20))


def cut(r):
    """Invert the entropy ratio in log frequency."""
    lo,hi = -110.,1.
    for _ in range(62):
        h = (lo+hi)*.5
        x = exp(h)
        val = 1-log(-expm1(-x))*expm1(x)/x
        if val > r:
            lo = h
        else:
            hi = h
    assert abs(val-r) < 1e-11 and x<2.5
    return x


def fractions(c,a,b,n):
    power, entropy, deficit = 0.,0.,0.
    r0,r1,q0,q1 = 0.,0.,0.,0.
    # Use t=sqrt(d) to remove the endpoint singularity of the weight.
    for t,w in rule(n):
        d = t*t
        weight = 6*w*d*sqrt(2-d)*(1-d)/(24*zeta)
        r = a+b*d
        x = cut(r)
        # Integrate the power, then integrate the entropy by parts.
        E = x**5*sum(q*y**4/expm1(x*y) for y,q in energy_nodes)
        S = (5*E-x**4*log(-expm1(-x)))/4
        power += weight*E
        entropy += weight*S
        deficit += weight*E*d
        deriv = weight*x**5/expm1(x)/((r-1)*(x/(-expm1(-x))-1)-1)
        r0 += deriv*(r-c)
        r1 += deriv*(r-c)*d
        q0 += deriv*(d-demand)
        q1 += deriv*(d-demand)*d
    return power,entropy,deficit,r0,r1,q0,q1


def optimum(c,n):
    if c == 1.25:
        lo,hi = 0.,.5
        for _ in range(54):
            v = (lo+hi)/2
            d = sum(3*w*t*t*(v*t)**2/(1+sqrt(1-(v*t)**2)) for t,w in rule(n))
            if d < demand:
                lo=v
            else:
                hi=v
        return v**3
    a,b = (1.6,24.) if c < 3 else (3.6,35.)
    if c < 1.9:
        a,b = 1.44,22.8
    for _ in range(20):
        p,s,d,i,jj,k,l = fractions(c,a,b,n)
        U,V = s-c*p,d-demand*p
        if abs(U)+abs(V) < 1e-14*p:
            break
        det = i*l-jj*k
        a -= (l*U-jj*V)/det
        b -= (i*V-k*U)/det
    beta = 1/(c-a-b*demand)
    assert beta > 0 and b>0
    assert abs(U)/p<1e-12 and abs(V)/p<1e-13
    print("C, beta, lambda, normal-incidence cutoff",c,beta,beta*b,cut(a))
    return p


if __name__ == "__main__":
    for c,ref in [(1.25,.00603149157454),(1.824052145396,.00013942776225612),(2.,4.60513393076e-5),
                  (4.13796790411,1.29189837474e-9)]:
        low,high = optimum(c,48),optimum(c,96)
        print("C, fraction, required eps X^2, relative change",c,high,1/(sky*high),abs(low/high-1))
        assert abs(low/high-1)<1e-8
        assert abs(high/ref-1)<1e-8
