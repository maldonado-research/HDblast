"""Bosonic ports on a stationary emitting layer. Python standard library.

Compare closed formulas with direct mode integrals, passive gray attenuation
with a lossless low-pass selector, and finite spectra with the variational bound.
"""
from math import exp, expm1, fsum, log, log1p, pi

if not __debug__:
    raise RuntimeError("Enable assertions")

H = pi**2/6
BENCHMARK = 4.13796790411


def li2(y):
    """Real dilogarithm on the unit interval, with reflection for y > 1/2."""
    assert 0 <= y <= 1
    if y == 1:
        return H
    if y > .5:
        return H-li2(1-y)-log(y)*log1p(-y)
    total = 0.
    term = y
    for k in range(1, 64):
        addition = term/(k*k)
        total += addition
        if addition < 1.e-17:
            break
        term *= y
    return total


def gray_entropy(t):
    """Dimensionless integrated entropy A(t) of one output at transmission t."""
    assert 0 <= t <= 1
    if not t:
        return 0.
    return t*(H+.5*log(t)**2)+H-(1-t)*li2(1-t)


def gray(t):
    """Outgoing and locally accessible entropy ratios, followed by the gap."""
    out, back = gray_entropy(t), gray_entropy(1-t)
    return out/(H*t), (2*H-back)/(H*t), (out+back-2*H)/(H*t)


def occupation(x):
    return 1/expm1(x)


def entropy(n):
    return log1p(n)+n*log1p(1/n) if n else 0.


def marginal(x):
    """Maximum temperature times entropy removed per transmitted energy at x."""
    return 1.-log(-expm1(-x))*expm1(x)/x


def selector(x):
    """Power fraction, storage allowance per capacity, and entropy ratio."""
    y = -expm1(-x)
    rho = li2(y)/H
    psi = rho-x*log(y)/H
    return rho, psi, 1+psi/rho


def invert(fun, target, lo, hi):
    """Bisection for a decreasing function."""
    assert fun(lo) > target > fun(hi)
    for _ in range(64):
        mid = .5*(lo+hi)
        if fun(mid) < target:
            hi = mid
        else:
            lo = mid
    return .5*(lo+hi)


def integrate(f, n=2048, upper=4.):
    """Simpson integration on log frequency from -44 to upper."""
    assert n % 2 == 0
    dt = (upper+44)/n
    def term(k):
        x = exp(k*dt-44)
        return x*f(x)*(1 if k in (0,n) else 2 if k%2==0 else 4)
    return fsum(term(k) for k in range(n+1))*dt/3


def check_modes():
    assert abs(integrate(lambda x:x*occupation(x))-H) < 1e-13
    assert abs(integrate(lambda x:entropy(occupation(x)))-2*H) < 1e-13
    print("transmission  C_out  C_local  information times T per energy")
    for t in (.01,.05,.1,.2,.5,.9,1.):
        out, local, gap = gray(t)
        assert 1 < local <= 2 <= out and gap >= 0
        assert abs(out-local-gap) < 2e-14
        for n in (1024,2048):
            a = integrate(lambda x:entropy(t*occupation(x)), n)
            b = integrate(lambda x:entropy((1-t)*occupation(x)), n)
            assert abs(a/(t*H)-out) < 2e-12
            assert abs((2*H-b)/(t*H)-local) < 2e-12
        print(*(f"{v:.12g}" for v in (t,out,local,gap)))

    # For each thermal input and return, compare excess available energy
    # with the explicit relative entropy between two geometric distributions.
    for i in range(1,201):
        x = i/20
        n = occupation(x)
        assert marginal(x) > marginal(x+.01)
        for t in (.001,.2,.6,.99,1.):
            m = (1-t)*n
            removed = entropy(n)-entropy(m)
            relative = log((1+n)/(1+m))
            if m:
                relative += m*log(m*(1+n)/(n*(1+m)))
            assert 0 <= removed <= t*entropy(n)+1.e-14
            assert abs(removed-x*t*n-relative)<2e-14
            assert relative >= -1.e-14


def check_cutoffs():
    print("C  single-mode gap limit  low-pass cutoff  power fraction  capacity / power")
    for c in (BENCHMARK,4.2,4.5,5.,6.,8.,10.):
        gap = invert(marginal,c,1e-6,2.)
        x = invert(lambda v:selector(v)[2],c,1e-6,3.)
        rho, psi, val = selector(x)
        assert abs(marginal(gap)-c)<1e-12 and abs(val-c)<1e-12
        for n in (4096,8192):
            a = integrate(lambda v:v*occupation(v),n,log(x))
            b = integrate(lambda v:entropy(occupation(v)),n,log(x))
            assert abs(a/(H*rho)-1) < 1e-9
            assert abs((b-a)/H-psi) < 1e-10
            assert abs(b/a-c) < 2e-9
        print(*(f"{v:.12g}" for v in (c,gap,x,rho,1/rho)))
    t = invert(lambda v:gray(v)[0],BENCHMARK,.001,.99)
    print("Gray output reaches benchmark at",t,"local ratio",gray(t)[1])


def check_sorted_spectra():
    # Independent finite mode tests. The last fraction in the sorted sum
    # contributes a linear upper bound even for a partially open port.
    def compare(transmit):
        data = []
        for j in range(-1200,301):
            x = exp(j/100)
            n = occupation(x)
            t = transmit(x)
            power = x*x*n/100
            local = x*(entropy(n)-entropy((1-t)*n))/100
            data.append((power,marginal(x),power*t,local))
        budget = fsum(item[2] for item in data)
        removed = fsum(item[3] for item in data)
        best = 0.
        for power,c,_,_ in data:
            best += c*min(power,budget)
            budget -= min(power,budget)
        assert budget < 1e-12 and removed <= best+1e-12
        return best-removed

    assert abs(compare(lambda x:float(x<.3))) < 1e-12
    for t in (.1,.5,.9):
        assert compare(lambda _:t) > .01
        assert compare(lambda x:float(x>t)) > .01
        assert compare(lambda x:exp(-t*x)) > .01
    print("Mode integrals, relative entropy, cutoffs and spectral order passed")


if __name__ == "__main__":
    check_modes()
    check_cutoffs()
    check_sorted_spectra()
