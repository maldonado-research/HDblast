"""Independent scalar modes on S^3. Conditional local test. Standard library."""
from math import pi, sqrt, exp, expm1, log, log1p, ceil, fsum, cos

if not __debug__:
    raise RuntimeError("Enable assertions")

e, j, eps, Z = 1.8, .17837454171008, .01, 1.03692775514337
H = pi*pi/6
demand = 18*e**3*j


def tail(x):
    """Integral of t/(exp(t)-1) above x by a dilogarithm series."""
    y = exp(-x)
    q = y if x > .7 else -expm1(-x)
    term, total = q, q
    for i in range(2,100):
        term *= q
        s = total+term/(i*i)
        if s == total:
            break
        total = s
    return (total-x*log1p(-y) if x > .7 else H-total)/H


def count(b,limit):
    """Capacity in units of a single radial channel with b=e X sin(theta)."""
    if b == 0.:
        return 1.
    return 1+fsum((l+1)**2*tail(sqrt(l*(l+2))/b) for l in range(1,ceil(limit*b)+1))


def rule(n):
    """Gauss-Legendre on [0,1] with even order."""
    for i in range(n//2):
        r = cos(pi*(i+.75)/(n+.5))
        for _ in range(12):
            a,b = 1.,r
            for k in range(2,n+1):
                a,b = b,((2*k-1)*r*b-(k-1)*a)/k
            d = n*(a-r*b)/(1-r*r)
            if abs(b/d) < 3e-16:
                break
            r -= b/d
        w = 1/((1-r*r)*d*d)
        for sign in (-1,1):
            yield (1+sign*r)/2,w


def test(X,n,limit):
    radial = eps/(X*demand)
    total = radial*count(e*X,limit)
    assert radial < 1
    if total < 1:
        return radial,total,None,None
    l, h = 0.,1.
    for _ in range(50):
        v = (l+h)*.5
        if radial*count(e*X*v,limit) < 1:
            l=v
        else:
            h=v
    # Layer-cake integration. At least 1 - M(v) of the target flux
    # must exceed this angle for each v below the limiting sine.
    cut = .5*(l+h)
    terms = []
    for node,w in rule(n):
        v = cut*node
        terms.append(w*v/sqrt(1-v*v)*(1-radial*count(e*X*v,limit)))
    loss = cut*fsum(terms)
    assert abs(radial*count(e*X*cut,limit)-1)<1e-11
    # Crude analytic cross-check from D(b) <= 1+b^3.
    v0 = ((1-radial)/(radial*(e*X)**3*24*Z/H))**(1/3)
    assert cut >= v0 and loss >= .3*(1-radial)*v0**2
    return radial,total,cut,loss


if __name__ == "__main__":
    print("18 e^3 f*, continuum coefficient",demand,8*Z/(3*pi*pi*j))
    assert tail(0.) == 1.
    assert all(tail(k/10)>tail((k+1)/10) for k in range(120))
    assert abs(tail(log(2))-(.5+log(2)**2/(2*H)))<1e-14
    assert abs(sum(w for x,w in rule(32))-1)<1e-14
    assert test(5,16,40)[1] < 1
    print("X, radial capacity, total, sine, normal deficit, refinement")
    for X,ref in zip([10,30,100,300],[.26565529404255,.052978265238408,
                                    .010367965229681,.0023850093828361],strict=True):
        a = test(X,24,44)
        b = test(X,48,56)
        diff = max(abs(x-y)/max(1.,y) for x,y in zip(a,b,strict=True))
        print(X,*(f"{v:.13g}" for v in (*b,diff)))
        assert diff<1e-8 and abs(b[-1]-ref)<1e-10
