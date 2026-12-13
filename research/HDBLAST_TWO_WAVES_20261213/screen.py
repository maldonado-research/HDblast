"""Integer and rational checks for the fully coupled two-cell bound in screen.md."""
import json
from fractions import Fraction as F
from pathlib import Path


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


# Separate upper comparison for the primary magnetic split, up to s=400000.
P = 10**60
C3, C12 = 142*D//10**11, 565*D//10**11


def growth(pair, c, g, d):
    """Mode magnitudes in 1/P, coefficients and conformal duration in 1/D."""
    x, y = pair
    y += ceil(P*d, D*10**22)  # absolute integrated current, placed at left
    den = 2*D**4-c*g*d*d
    assert den > 0
    return (ceil(2*D**2*(D**2*x+c*d*y), den),
            ceil(2*D**2*(D**2*y+g*d*x), den))


def enclose(schedule):
    """A-priori receiver boxes on each knot, conditional on the bootstrap."""
    a, h0, phi, u = schedule["first_state"][:4]
    assert F("4.699") < F(a) < F("4.71") and F("-.000046") < F(h0) < F("-.000045")
    contact = schedule["crossings"]["contact"]
    assert [contact[k] for k in ("a", "H", "phi", "u")] == [a,h0,phi,u]
    assert phi == u == 0 and 5201350000 < schedule["B"] < 5201360000
    knots = schedule["incident"]
    assert knots[0] == [0, 0]
    mode3, mode12 = (32*P//10**19,0), (P//10**19,0)
    t = j = ph0 = u0 = (0, 0)
    flux = acc = weighted = 0
    end, delay = D//500, 48*D//100000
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
        if t[0]*452540941 <= 400000*D:
            g = ceil(5201360000*max(map(abs, speeds)), 452540941)+C12
            d = ceil(h[1]*452540942*10000, 9999)
            mode3 = growth(mode3, C3, g, d)
            mode12 = growth(mode12, C12, g, d)
            total = mode3[1]+mode12[1]
            assert total < P//200 and mode3[1] < P//10**6
            if t[0]*452540941 <= 385000*D:
                assert total < P//1000
            if t[0]*452540941 <= 360000*D:
                assert total < P//10000
            if tt[1]*452540942 >= 360000*D:
                assert speeds[0] > D//10
        peak = max(map(abs, slopes))
        acc = max(acc, peak)
        weighted = max(weighted, peak*max(tt[1]-delay, 0))
        if tt[0] >= end:
            break
        u0 = intersect(speeds, advance(u0, h, slopes))
        ph0 = intersect(phis, advance(ph0, h, speeds))
        t, j = tt, jj
    else:
        raise ValueError("Missing incident signal")
    assert flux*10**5 < 1313*3*D**2
    assert acc < 5600*D and weighted*20 < D**2
    return flux/(3*D**2), acc/D, weighted/D**2


def expminus(x):
    """Enclose exp(-x) from the two binomial inequalities."""
    n = 2**20
    lo, hi = 1-x/n, 1/(1+x/n)
    assert 0 < lo <= hi
    a = lo.numerator*D//lo.denominator
    b = ceil(hi.numerator*D, hi.denominator)
    for _ in range(20):
        a, b = a*a//D, ceil(b*b, D)
    return F(a,D), F(b,D)


def check(data):
    lam, Lam, B = 452540941, 452540942, 5201360000
    m, M = F(".28611"), F(".28612")
    assert lam < data["rate"] < Lam and m < F(data["mu"]) < M
    assert data["epsilon"] == 2e-25
    assert set(data["inputs"]) == {f"{i}-{k}" for i in (0,1) for k in (8192,16384)}
    print("Pulse-grid   flux upper    |du/dt| upper   weighted upper (rounded)")
    for name, signal in data["inputs"].items():
        print("%-10s   %.8f    %11.4f    %.8f" % ((name,) + enclose(signal)))

    # Shell bootstrap
    eps, T, delay = F("2e-25"), F(".002"), F(".00048")
    alpha, H, u, E = map(F, (".9999", ".03", ".168", ".0132"))
    assert 1-H*T > alpha and F("4.699")*alpha > F("4.69")
    assert (F("1e-60")+F(".01313"))/(1-6*H*T) < E
    assert 2*E < u*u and u*T < F(".0004")
    assert -1/F("4.71")**2+2*E*(2+E) < F(".009")
    assert -F(".000045")+F(".009")*T < 0
    assert F(".000046")+T*(1/F("4.69")**2+2*H**2+(1+E)*6*E)+2*E < H

    # Energy and growth bounds
    R, delta, z0 = F(".046"), F(".001"), F(".035")
    c, g, x0 = F("5.65e-9"), F("1.94"), F("5e-18")
    horizon = 906000
    assert 2*F("1e-35") < x0**2 and 12/(F("4.699")*lam) < c
    assert Lam*T/alpha < horizon and B*u/lam+c < g
    assert F("5e-36")+g*R*(x0*horizon+c*R*horizon**2/2) < 10
    assert 10*eps/alpha**4 < F("2.1e-24")
    assert eps*B*(x0+c*R*horizon)*R/alpha**4 < F("1.3e-20")
    assert 3*H*u+F("1.3e-20") < F(".02")
    early = F("5e-8")
    assert g*c*(Lam*delay/alpha)**2 < 23**2
    assert c/g < F(".0001")**2
    assert x0*F("1.0001")*F("2.72")**23 < early
    drive = B*(5601*early + c*R*Lam/alpha*(F(".05")+H*u*T))/lam**2 + g*c*R
    assert drive < F("6.61e-10")

    # Cohort bounds. Use e^{-256} < 2.7^{-256} for the tiny prefix.
    pi0, pi1, q = F("3.14"), F("3.142"), F(".303")
    k, K, d, dmax = map(F, (".00147", ".00149", ".256", ".258"))
    assert k < q**2/(2*pi1**3) < q**2/(2*pi0**3) < K
    assert d < pi0*(m*alpha)**2 < pi1*M**2 < dmax
    U2 = M**2+R/pi0
    atten = expminus(d/R)[1]
    count, small = F(".012"), F("1e-100")
    assert K*R**2*atten*horizon < count
    assert d/delta == 256 and K*delta**2*F("2.7")**(-256)*horizon < small
    Jb, A = F("9e-8"), F("6.8e-10")
    assert (K*R*atten)**2*U2 < Jb**2
    assert drive + H*count/(2*lam) + delta*small/(m*alpha) < A
    slope, lag = F("8.3e-6"), F(".0003")
    assert (slope-2*Jb) > 0 and 2*A*(R+delta) < (slope-2*Jb)**2
    assert (z0-lag)*lag > slope
    response = F(".78")
    assert (m*alpha)**4 > response**2*U2**2*(1+U2)

    def lower(z):
        return response*k*z*(z-lag)*expminus(dmax/(z-lag))[0]

    assert lower(z0) > A
    width = (R-z0)/100
    work = sum(lower(z0+i*width) for i in range(100))*width
    assert 2*A*(z0+delta) < F("7e-6")**2
    budget = A*(R+delta) + Jb*(F("7e-6")+Jb)
    assert budget < F("3.27e-11") < F("3.89e-11") < work
    assert R/alpha**2 < F(".04601")
    print("Drive derivative cap %.7g, current response integral >= %.7g, budget <= %.7g (rounded)"
          % (float(drive), float(work), float(budget)))
    # Comparison before the first possible reversal for f=.001.
    assert F("3.2e-18")**2 >= F(".999e-35") and F("1e-19")**2 == F(".001e-35")
    assert 3/(F("4.699")*lam) < F(C3,D) and F(C12,D) == c
    r0 = F(".005")
    assert d/r0 > 51 and U2 < 1
    assert K*(r0**2*horizon+r0)/F("2.7")**51 < F("1e-22")
    assert 5201350000*alpha/(10*Lam) > c
    assert F(".001")-F("1e-6")-F(".0001") > horizon*F("1e-22")
    assert 400000 < lam*T
    print("No activated reversal through s=400000 for the primary split")

    # Conditional continuation to the older deadline, independent of current law.
    assert F("4.5")**2 > 20 and 18600**2*c > g
    assert F("4.5")+18600*(x0+c*R*horizon) < 9
    assert 735996 < lam*T
    for start, exponent, cap in [(600000,29,F("4e-11")), (640000,21,F("1.1e-14"))]:
        assert g*c*(2*(735996-start)/alpha)**2 < exponent**2
        assert eps*81*F("2.72")**exponent/(2*alpha**4) < cap
    print("Two-cell check passed")


if __name__ == "__main__":
    check(json.loads((Path(__file__).parent/"base/base/input.json").read_text()))
