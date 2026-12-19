"""Conditional entropy ceilings. Standard library only, assertions required."""
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Enable assertions")

here = Path(__file__).resolve().parent
m = run_path(str(here/"material.py"))
e, A, g, B, s, t1, t2 = (m[key] for key in ("e", "A", "g", "B", "s", "t1", "t2"))
start = m["segment"](m["initial"], s, 0., 768)
sigma0 = start[0]
target = 1.0568242627433


def margins():
    upper = run_path(str(here/"reduction.py"))["exp_upper"]
    duration, H, b2 = Q("1.672"), Q(".497"), Q("3.206")
    # Enclose duration without assuming the numerical wall age at return.
    lower = run_path(str(here/"cost.py"))["exp_bounds"]
    z = Q(".406")
    assert Q(17,64)-z*z+10*z**4 < Q(".62")**2
    assert 10*Q(".316")**2 < 1 and Q(17,64) < Q(".516")**2
    assert upper(Q(".62")*Q(".39"))*Q(".316") < Q(".405")
    assert upper(Q(".516")*Q("1.61"))*Q(".134") < Q(".316")
    assert Q("3.671418026706")-2 < duration
    z = Q(".134")
    assert z**4/H/(1-Q("2.63")*z**2/(2*H)) < Q(".0007")
    # Lower bound for source time up to opening and upper bound on ramp times.
    u = Q("1.689")*Q(".133")*(1-1/lower(Q(".516")*Q("1.27"))[0])
    assert u/(Q(".516")*Q("1.641")) > Q(".1275")
    assert Q(".064")/(Q("1.2")-Q(".179"))+Q(".064")/Q("1.2") < Q(".117")
    K = Q(".134")*(1-1/upper(H*duration))/(H*Q("1.622"))
    assert K < Q(".094")
    assert Q("4.24")-(Q("4.48")-12*K)/Q("1.8")**2 < b2 < Q("1.791")**2
    assert (Q("1.791")-Q("1.689"))/(Q("2.059")-Q("1.690")) < Q(".28")
    c = Q("4.54")
    assert 1-c*Q(".28")/2 > 0
    assert Q("4.5")-1-c*c*Q(".28")/2 > 0
    slope = Q("4.5")+6*b2*(c-1)/Q("1.8")
    assert upper(slope*K) < 54
    assert Q(".25")-5*Q(".0007")*54 > Q(".055")
    assert 4**2*(Q("2.059")-Q("1.865")) > Q("2.060")-Q("1.689")
    print("Entropy comparison margins passed")


def exposure(c, fixed, n):
    # c bounds T*sigma_out, or T_initial*sigma_out when fixed is True.
    def vacuum(loss):
        v = (c-1)*loss
        return v-c*c*loss**2/(4*sigma0) if fixed else v

    def rate(loss):
        sigma = sigma0-loss
        b = A-2*e*sigma
        return sigma*(g-8*sigma)-6*b*vacuum(loss)/e

    def rhs(row):
        loss, z, Y, _, _ = row
        sigma = sigma0-loss
        b = A-2*e*sigma
        mu = e*e*(A*A-b*b)
        H = sqrt((B+Y*z**4)**2-1-z*z+mu*z**4)
        x = B+Y*z**4+H
        du = z*b/x
        dl = du*rate(loss)
        assert dl > 0 and 0 <= vacuum(loss) < sigma
        temp = sqrt((sigma-vacuum(loss))/sigma0)
        return dl, -H*z, 2*e**3*b*dl/x, du, dl*c/(1 if fixed else temp)

    row = (0., *start[1:4], 0.)
    dt = (t1-s)/n
    for _ in range(n):
        def shift(d, scale):
            return tuple(v+dt*scale*w for v,w in zip(row,d,strict=True))
        a = rhs(row)
        b = rhs(shift(a,.5))
        d = rhs(shift(b,.5))
        h = rhs(shift(d,1.))
        row = shift((x+2*y+2*z+w for x,y,z,w in zip(a,b,d,h,strict=True)),1/6)
    loss,z,Y,u,out = row
    sigma = sigma0-loss
    # Entropy with T_initial = 1, evaluated from thermal density.
    assert abs(2*sqrt(sigma0*(sigma-vacuum(loss)))+out-2*sigma0) < 5e-11
    # Independent quadrature of elapsed source time versus energy lost.
    du = sum((1 if j in (0,2048) else 4 if j%2 else 2)/rate(loss*j/2048)
             for j in range(2049))*loss/(3*2048)
    assert abs(du-(u-start[3])) < 3e-10
    end = m["segment"]((sigma,z,Y,u,0.,0.,0.),t2-t1,0.,256)
    return end[4]/(t2-t1), rate(loss)/(sigma*(g-8*sigma)), end[1]**4*end[2]


def solve(n):
    baseline,_,rho = exposure(1.,False,n)
    assert abs(baseline/8.39788543331e-7-1) < 1e-8
    result = []
    for c,want in [(1.25,1.01102494034),(2.,1.03291588503)]:
        flux,a,d = exposure(c,False,n)
        assert abs(flux/baseline-want)<2e-9
        print("T sigma, mean, fraction before opening, density",c,flux/baseline,a,d/rho)
        result.extend([flux/baseline,a,d/rho])
    for fixed, left, right in [(False,4.,4.2),(True,4.5,4.54)]:
        def ratio(c):
            return exposure(c,fixed,n)[0]/baseline
        lo,hi = left,right
        assert ratio(lo)<target<ratio(hi)
        for _ in range(36):
            mid = (lo+hi)/2
            if ratio(mid)<target:
                lo = mid
            else:
                hi = mid
        print(n,"fixed sigma" if fixed else "fixed product",
              "C, mean ratio, fraction just before opening, closing density ratio")
        for c in (left,(lo+hi)/2,right):
            flux,a,d = exposure(c,fixed,n)
            vals = (c,flux/baseline,a,d/rho)
            print(*(f"{v:.12g}" for v in vals))
            result.extend(vals)
    return result


if __name__ == "__main__":
    margins()
    # Necessary normalized entropy current with no uniform per-energy cap.
    w = .03957851/(2*sigma0)
    max_loss = sigma0-m["exact"](sigma0,0.,.65-start[3])
    for nu in (.5,.8):
        r = (1-w)/(nu+sqrt(nu*nu-(2*nu-1)*(1-w)))
        best_loss = min(max_loss,2*nu*sigma0*r*(1-r))
        def requirement(loss):
            return (2*sigma0*(1-sqrt(1-w-loss/sigma0)) /
                    (loss**nu*((.65-start[3])*sigma0*(g-8*sigma0))**(1-nu)))
        limit = requirement(best_loss)
        grid = min(requirement(max_loss*j/10000) for j in range(1,10001))
        assert -1e-12 <= grid-limit < 2e-8
        print("current exponent, minimizing loss, lower estimate",nu,best_loss,limit)
    diff = max(abs(x-y) for x,y in zip(solve(192),solve(384),strict=True))
    print("largest change",diff)
    assert diff < 1e-7
