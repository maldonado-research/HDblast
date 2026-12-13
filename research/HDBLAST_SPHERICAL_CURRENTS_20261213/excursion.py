"""Integer and rational checks for the work and impulse bounds in excursion.md."""
import json
from fractions import Fraction as F
from pathlib import Path
from math import isqrt


if not __debug__:
    raise SystemExit("Run without -O so all checks are active.")

# Fixed-point endpoints are integers in units of 1/D. The b_s bracket uses 1/S.
D = 10**18
S = 10**7
B_NUM = (95*S*4761*D**2)**10 * (100*D**2)


def ceil(n, d):
    return -((-n)//d)


def bracket(x):
    n, d = x.as_integer_ratio()
    return n*D//d, ceil(n*D, d)


def coupling(p):
    """Enclose b_s(p/D). Only integer inequalities validate the candidate."""
    z = (10**6*p)**2
    den = (4761*D**2 + z)**10 * (100*z + D**2)
    b = int(S*95*(z/D**2 + .01)**(-.1)/(1 + z/(4761*D**2)))
    assert 0 <= b-1 and (b-1)**10*den <= B_NUM <= (b+2)**10*den
    return (b-1)*(D//S), (b+2)*(D//S)


def potential(p):
    """V_phi on a single endpoint."""
    l = 12*D//10000
    n = 636*D*p*(l-p)
    return n//(10*l*l), ceil(n, 10*l*l)


def product(a, b):
    q = [x*y for x in a for y in b]
    return min(q)//D, ceil(max(q), D)


def intersect(a, b):
    r = max(a[0], b[0]), min(a[1], b[1])
    assert r[0] <= r[1]
    return r


def advance(initial, h, slopes):
    dl, dr = product(h, slopes)
    return initial[0]+dl, initial[1]+dr


def acceleration(u, phi, j):
    l, r = phi
    assert -D//2500 <= l <= r <= D//2500
    b = (coupling(max(abs(l), abs(r)))[0], coupling(max(0, l, -r))[1])
    x, y = product(b, j)
    h, k = product(product(b, b), u)
    return 2*x-k-potential(r)[1]-D//50, 2*y-h-potential(l)[0]+D//50


def enclose(schedule):
    """A-priori receiver boxes on each knot, conditional on the bootstrap."""
    a, h0, phi, u = schedule["first_state"][:4]
    assert F("4.699") < F(a) < F("4.71") and F("-.000046") < F(h0) < F("-.000045")
    contact = schedule["crossings"]["contact"]
    assert [contact[k] for k in ("a", "H", "phi", "u")] == [a,h0,phi,u]
    assert phi == u == 0 and 5201350000 < schedule["B"] < 5201360000
    # Residual for the archived mass, before the tiny initial correction from e.
    gap = F(h0)**2 + 1/F(a)**2 - F(contact["mass"])/F(a)**4
    assert abs(gap) + 3*F("2e-60") < F("1e-12")
    knots = schedule["incident"]
    assert knots[0] == [0, 0]

    t = j = ph0 = u0 = (0, 0)
    flux = vn = 0
    late_min = D
    end = D//500
    for tn, jn in knots[1:]:
        tt, jj = bracket(tn), bracket(jn)
        h = tt[0]-t[1], tt[1]-t[0]
        assert h[0] > 0
        # Positive flux. The entire final segment overestimates a partial segment.
        flux += h[1]*sum(product(a,b)[1] for a,b in [(j,j), (j,jj), (jj,jj)])
        current = min(j[0], jj[0]), max(j[1], jj[1])
        span = (0, h[1])
        speeds = (-168*D//1000, 168*D//1000)
        phis = intersect((-D//2500, D//2500), advance(ph0, span, speeds))
        for _ in range(4):
            slopes = acceleration(speeds, phis, current)
            speeds = intersect(speeds, advance(u0, span, slopes))
            phis = intersect(phis, advance(ph0, span, speeds))
        vn += (max(0,-slopes[0])+6*D//1000)*h[1]
        if tt[1]*452540942 >= 300000*D:
            late_min = min(late_min,speeds[0])
        if tt[1] >= end:
            assert 209*D//10**6 < phis[0] <= phis[1] < 272*D//10**6
        if tt[0] >= end:
            break
        u0 = intersect(speeds, advance(u0, h, slopes))
        ph0 = intersect(phis, advance(ph0, h, speeds))
        t, j = tt, jj
    else:
        raise ValueError("Missing incident signal")
    assert flux*10**5 < 1313*3*D**2
    neg = F(vn, D**2) * F(5201360000,452540941)
    assert neg < F(".102")
    assert late_min > 118*D//1000
    return F(flux,3*D**2), neg, F(late_min,D)


def exp_lower(x):
    """Prove a lower bound for exp(-x) by downward rounding (1-x/2^20)^2^20."""
    n = 2**20
    assert x >= 0
    if x >= n:
        return F(0)
    q = 1-x/n
    a = q.numerator*D//q.denominator
    for _ in range(20):
        a = a*a//D
    return F(a,D)


def angular_lower(rate, shape):
    """Integrate an affine minorant of Phi via exact lower moment boxes."""
    k = F(".258")/rate
    if shape == "orthogonal":
        return exp_lower(k)
    # At a fixed radial coordinate, phase averaging gives w=(1-p)w3+p w12.
    # Round down the profile squares on each bin and take a tangent in w.
    p = {"same": F(".54"), "apart": F(".53"), "pure": F(1)}[shape]
    left = right = F(0)
    bins = 512
    for i in range(bins):
        t = F(i, bins)
        h = 1-t-F(1,bins) if shape == "apart" else t
        w3, w12 = 8*t, 11*h**10
        z = (1-p)*w3+p*w12
        # Tangency point is u^2. The approximation to sqrt(z) need not be tight.
        u = F(isqrt(z.numerator*D**2//z.denominator),D)
        if u == 0:
            continue
        e = exp_lower(k/u)
        for_value = u**3
        slope = (3*u+k)/2
        for side in (0,1):
            w = w3 if side==0 else w12
            b = for_value + slope*(w-u*u)
            # The exact exponential multiplies both endpoints of this affine
            # function. Replacing it by a common lower value is safe via
            # nonnegativity of Phi, including where the affine value is negative.
            if side == 0:
                left += e*b
            else:
                right += e*b
    return (right if shape == "pure" else min(left,right))/bins


def check(data):
    lam, Lam, B = 452540941, 452540942, 5201360000
    mu = F(".28612")
    eps = F("2.001e-25")
    assert lam < data["rate"] < Lam and 0 < F(data["mu"]) < mu
    assert 0 < F(data["epsilon"]) < eps
    assert set(data["inputs"]) == {f"{i}-{k}" for i in (0,1) for k in (8192,16384)}
    print("Pulse-grid    flux upper     downward variation upper    late speed lower (rounded)")
    for name,signal in data["inputs"].items():
        flux, vn, speed = enclose(signal)
        print("%-10s    %.9f          %.9f          %.9f" % (name, float(flux), float(vn), float(speed)))

    # Bootstrap the shell by continuity, temporarily requiring r <= 2e-13.
    T, R, delta = F(".002"), F("2e-13"), F("1e-12")
    alpha, H, u, E = map(F, (".9999", ".03", ".168", ".0132"))
    Q0, X0 = F("5.01e-36"), F("3.17e-18")
    assert F("1e-35") < X0**2 and F("1e-35")/2 < Q0
    assert eps*Q0 < F("2e-60")
    assert 1-H*T > alpha and F("4.699")*alpha > F("4.69")
    assert (F("2e-60")+F(".01313"))/(1-6*H*T) < E
    assert 2*E < u*u and u*T < F(".0004")
    assert -1/F("4.71")**2+2*E*(2+E)+2*delta < F(".009")
    assert -F(".000045")+F(".009")*T < 0
    assert F(".000046")+T*(1/F("4.69")**2+2*H**2+(1+E)*6*E+2*delta)+2*E < H
    assert 3*H*u+B*R < F(".02") and H*u < F(".006")
    assert 2*E*B**2 < (F("1.87")*lam)**2
    assert F("1.87") + F(".102") < F("1.98")
    assert F("1e-24") < F("1.44e-22")*F(".118")**2/2
    horizon = 906000
    c = F("5.65e-9")
    assert Lam*T/alpha < horizon and 12/(F("4.699")*lam) < c

    # The source is allowed to omit up to 1e-23 of the rate per unit conformal time.
    pi = F("3.142")
    assert F(".303")**2/(2*pi**3) > F(".00147")
    assert pi*mu**2 < F(".258")
    assert sum(F(1,1) / f for f in (1,1,2,6,24,120)) + F(7,6*720) < F("2.72")

    print("Profile       band  fraction   A/T*     Q upper    D at hit lower    r upper (rounded)")
    for shape,n,frac,rho,limit in [
        ("same",12,"1",".0123","1.4e-25"),
        ("apart",12,"1",".0163","2.5e-25"),
        ("pure",12,"1",".0120","1.4e-25"),
        ("orthogonal",12,"1",".0323","1e-24"),
        ("orthogonal",14,"1",".0329","1.2e-24"),
        ("orthogonal",24,"1",".035","2.3e-24"),
        ("orthogonal",32,"1",".0362","3.3e-24"),
        ("orthogonal",64,"1",".0395","7.7e-24"),
        ("orthogonal",1000,"1",".061","2.9e-22"),
        ("orthogonal",10000,"1",".105","8.5e-21"),
        ("orthogonal",12,"1e-6","11","1.2e-19"),
        ("orthogonal",12,"1e-9","10500","1.1e-13")
    ]:
        length = horizon * F(rho)
        norm = length if shape == "orthogonal" else 2*length
        upper = Q0 + F("1.98")*(2*X0*norm + c*n/24*length**2)
        lower = F(".00147")*F(frac)*length**3*angular_lower(F(rho),shape)/(F("2.72")*horizon)
        lower -= F("1e-23")*horizon*norm
        assert lower > upper, (shape,float(lower),float(upper))
        density = eps*upper/alpha**4
        assert density < F(limit) < R
        print("%-12s %5d %9s %8s %12.6g %14.6g  %14.6g" %
              (shape,n,frac,rho,float(upper),float(lower),float(density)))
    # Reduced response in fixed regions and two-mode transport on the sphere.
    for kind,ratio,factor,limit in [("weak",F(11000),F(".001"),F("1.2e-13")),
                                    ("moving",F(".035"),F(".948"),F("1.2e-24"))]:
        length = horizon*ratio
        if kind == "moving":
            assert 13 < F("3.61")**2 and 2**3+11**3 < 37**2
            assert 2*37*horizon < F(".032")*F("4.699")*lam
            assert F("3.61")*horizon*(X0+c*length) < F(".019")*length
            assert 1-F(".032")-F(".019") > factor
        cost_length = factor*length
        lower = F(".00147")*cost_length**3*exp_lower(F(".258")*horizon/cost_length)
        lower = lower/(F("2.72")*horizon)-F("1e-23")*horizon*length
        upper = Q0 + F("1.98")*(2*X0*length + c*length**2/2)
        if kind == "moving":
            assert lower > F("6.8") and upper < F("5.63")
        assert lower > upper and eps*upper/alpha**4 < limit < R
        print(kind, "Q upper, D lower, r cap (rounded)",float(upper),float(lower),float(limit))
    print("Checked the continuous full-history density bounds.")


if __name__ == "__main__":
    check(json.loads((Path(__file__).resolve().parent/"base/base/input.json").read_text()))
