"""Verify the new stationary inequalities with rational arithmetic. Python 3."""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Enable assertions")

e, ref, N = F("1.8"), F(".10278215"), 1300000
I, Ihi = F("24.88"), F("24.89")
T, Th = 1020000, 1410000
M, Mh = 92000, 123000
r, R = F(".0375"), F(".068")
eta, eta_hi = F("1.06"), F("1.4")
b, bcap = F(".687"), F(".96")
scale = F("1.01")
trial = F(".00024")

def exp_lower(x):
    return sum(x**k/factorial(k) for k in range(26))

def integrals(j):
    low = factorial(j)*sum(F(1, n**(j+1)) for n in range(1, 41))
    return low, low + F(factorial(j), j*40**j)

def coeff(k):
    j = min(k+1, 23-k)
    x = F("3.1415926")*j/24
    y = F("3.1415927")*j/24
    def sine(v, m):
        return sum((-1)**i*v**(2*i+1)/factorial(2*i+1) for i in range(m))
    return 1/sine(y, 9), 1/sine(x, 8)

sl, sh = F(".109"), F(".1927")
A = F("2.059")
g = 3*A/e-e/A
common = (e*10**6)**3*ref*scale/800

def surface():
    # Sigma, f, d, g and the reserve interval as in the routing calculation.
    assert A**2 < 1+e**2
    assert F("2.56")-8*sl < F("1.7")
    assert e/(6*(A-2*e*sh)) < F(".22")
    kd = F(".22")*F(".0013")
    assert 3*kd < F(".00086")
    assert trial < F(".00024347")
    for z, u, c in [(trial, F(".9985"), F(".996")),
                    (F(".00086"), F(".998"), F(".995"))]:
        assert 1-F("1.7")*(kd+2*z/3) > u and u**5 > c**2
        assert sl*u/ref > F("1.02")**2 and sh/ref < F("1.41")**2
        assert (common*eta*(g-8*sh))**2*u**3 > M**6
    assert common*eta_hi*(F("2.56")-8*sl) < Mh**3
    assert r**3 < eta*F(".00005") and eta_hi*F(".00021") < R**3

def moments():
    # t <= 2 and t <= 4. Left side of the comparison uses the uncut density.
    L, H = F(".9963"), F("1.0059")
    q = eta_hi*F(".00021")
    assert (2*q)**2 < (1-L**2)**3 and (4*q)**2 < (1-1/H**2)**3
    lo, hi = F(".99979"), F("1.00021")
    t0 = F(".00019")
    assert F("1e-8")/(eta*F(".00005")) < t0
    loss0 = loss1 = left = F(0)
    for end, z, peak in [("1","10.56","1"),("1.25","9.80","1.17"),
                         ("1.5","9.22","1.32"),("2","8.38","1.59")]:
        end, z, peak = F(end), F(z), F(peak)
        assert N**3 > (Mh*z)**3*end and peak**3 >= end**2
        tail = z**4+4*z**3+12*z**2+24*z+24+F(".0005")**2*(z*z+2*z+2)
        delta = (F(".003")+tail/(exp_lower(z)-1))/I
        if end == F("1.5"):
            assert delta < F(".047")
        loss = delta*(end-left)/(1+left**8)
        loss0 += loss
        loss1 += loss*(F(".6") if end == 1 else peak)
        left = end
    base = lo*(F("1.0261")-t0-F(1, 7*2**7))
    a0 = L*(base-loss0)
    a1 = L*(lo*(F(".645")-t0-F(3,19*2**6))-loss1)
    assert F("1.16")**2*3/4 > 1
    far = 3*hi*8**8*q**7
    extra0 = F("1.16")*hi/(7*4**7)+far
    extra1 = 2*F("1.16")*hi*3/(19*4**6)+2*far/r**2
    h0, h1 = H*F("1.028")+extra0, H*F(".648")+extra1
    print("m0, m1, uncut m0 lower", *(float(x) for x in (a0,h0,a1,h1,L*base)))
    assert a0 > F(".993") and a1 > F(".618") and L*base > F("1.020")
    assert h0 < F("1.035") and h1 < F(".653")
    assert b*scale*F("1.38")*F("1.035") < 1
    assert F("1.38")**2 > F("1.239")**3
    assert F("1.239")*F(".618")/F("1.035") > F(".734")
    for beta, width, power, angular in [(bcap,eta,F(".993"),F("1.04")),
                                        (F(".90"),F("1.10"),F("1.020"),F("1.066"))]:
        assert beta*scale*width*F(".996")*power > 1
        assert width**2 < angular**3 and angular*F(".653")/power < F(".7023")
    assert F(".921")*scale*eta*F(".995")*F("1.020") > 1
    assert F("1.18")*eta > F("1.25")+F("1e-8")/F(".00005")
    wing = sum(L*(lo-F(".047"))/(1+F(k,100)**8)/100 for k in range(119,151))
    assert wing/F("1.035") > F(".024")
    assert (H*hi*(eta_hi/2)**7/7+extra0)/F(".993") < F(".013")

c = {k: coeff(k)[1] for k in range(0,24,2)}
rho = F(".0015")

def return_wave():
    assert max(c.values()) < F("7.67") and c[2] < F("2.62")
    u = F(".1")
    assert coeff(0)[0]/(1+u**24) > F("7.5")
    assert F("7.67")/(1-u*u) < F("7.8")
    assert F(".955")**24 > 1-b
    delta = F("7.5")*F(".045")*r
    assert delta-delta**3/6 > F(".01")
    assert 100*u**12 < rho
    for v, cosine in [(u,F(".73")), (F(".9"),F(".997"))]:
        assert 1-(R/v)**2 > cosine**2
        bound = R**2/(2*cosine*(1+cosine))
        assert bound*(F(".9")**10 if v==u else 1/v**2) < rho
    assert F("1.01")+202*rho**2 < F("1.011")
    assert F("2.02")+101*rho**2 < F("2.021")
    for beta, a, k0 in [(bcap,F(".87"),F(".14")), (F(".9"),F(".9"),F(".111"))]:
        assert a**24 < 1-beta
        assert F("1.01")*(1-a)/(1-a**24)+202*rho**2 < k0

def inventories():
    assert I < integrals(4)[0] < integrals(4)[1] < Ihi
    i1, i2, i3 = (integrals(j)[1] for j in (1,2,3))
    # pi^2/6 gives a tighter upper bound on I1.
    i1 = F("1.645")
    assert F("3.1415927")**2/6 < i1
    assert i3 < F("6.494") and 4*i2/M+4*i1/M**2 < F(".001")
    H = F("6.50")
    x = F(".512")
    assert x < N/(e*Th) < N/(e*T) < F(".71")
    assert i1*(F(1,2)+F(5,2*N))-x/3+x*x*F((N+1)**2,16*N*N) < F(".669")
    assert F(N*(N+1)*(2*N+1),6*M**3) < 945
    split = F(".18")
    assert split*exp_lower(F("1.72")) > 1
    other = sum(c[k]/(k-2) for k in c if k>=4)
    high = sum(c[k]/(k+4) for k in c)
    rem = c[2]*(945*split**3/3+H*F("1.72"))+H*other+H*high+F(".001")*19
    print("Capped storage integral remainder",float(rem))
    assert rem < 78
    for s, m, temp in [(sl,121000,F("1.028")), (sh,102000,F("1.368"))]:
        assert (common*eta_hi*(g-8*s))**2*F(".9985")**3 > m**6
        assert s*F(".9985")/ref > temp**2
        assert eta_hi*F(".669")*c[0]*F(N,m)**2/temp < 854
    tail = eta_hi*78/F("1.02")
    rev = 3*scale*F("2.021")*(854+tail)/(I*10**6)
    fwd = 3*scale*(F(".14")*854+F("1.011")*tail)/(I*10**6)
    assert r*exp_lower(F("3.4")) > 1
    total = F(".111")*c[0]*e**2*Th/(2*M**2)+F("1.011")*(19+c[2]*F("3.4")+other)/T
    uncut = 3*H*total/(I*F("1.020"))
    # Reverse, without truncation. Lower bound after destructive interference.
    assert F(".89")**24 < 1-F(".921")
    assert coeff(0)[0]/(1+F(1,4)**24) > F("7.1")
    assert F("7.67")/(1-F(1,4)**2) < F("8.3")
    assert F("3.66")**2 < F("7.1")*(1+F(".89")*(1-F(1,4)**24))
    assert (F("3.66")-rho*3)**2/F(".921") > F("14.4")
    assert integrals(3)[0]-2*i2/(4*M) > F("6.49")
    lower = 3*F("14.4")*F("6.49")*(1-16*R**2)*e/(2*Ihi*Mh*R*F("1.035"))
    print("Capped forward, reverse upper, uncut forward upper, reverse lower",
          *(float(v) for v in (fwd,rev,uncut,lower)))
    assert fwd < F(".000030") and rev < F(".000237") < trial and uncut < F(".000200")
    assert lower > F(".00108") > F(".00086")

if __name__ == "__main__":
    surface()
    moments()
    return_wave()
    inventories()
