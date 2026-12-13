"""Integer and rational inequalities for the Clifford torus comparison."""
from fractions import Fraction as F
from math import comb, factorial, isqrt

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

pi0, pi1, eu = F("3.141"), F("3.142"), F("2.72")
T, mu, q = 906000, F(".28612"), F(".303")
delta = F(".003")
rho = 1 - 2*delta
e0 = F(".00001")
seed = F("3.17e-18")
step = F("1e-15")


def floor_root(z):
    return isqrt(z // (step*step))*step


def ceil_root(z):
    return floor_root(z)+step


# First and last curl, largest azimuthal frequency, trial radius and
# minimum cutoff (both in millions), Q ceiling, conditional cost floor.
rows = [
    (3, 3, 1, 20, 30, 570000, 1000000),
    (4, 12, 2, 120, 220, 37000000, 48000000),
    (12, 12, 4, 1000, 2500, 4400000000, 4800000000),
    (3, 5001, 1, 4800, 7000, 970000000000, 980000000000),
    (4, 1500, 2, 5800, 11000, 775000000000, 785000000000),
    (5, 601, 3, 6000, 13000, 530000000000, 570000000000),
    (8, 400, 4, 7500, 17000, 680000000000, 750000000000),
    (11, 241, 5, 6500, 16000, 410000000000, 415000000000),
    (24, 160, 6, 7100, 19000, 425000000000, 435000000000),
    (35, 97, 7, 8300, 24000, 520000000000, 550000000000),
]


def common():
    assert sum(F(9**j, factorial(j)) for j in range(7)) > 1000
    assert sum(F(1, factorial(j)) for j in range(6))+F(7,6*720)<eu
    # Taylor error for radial multipliers r_plus and r_minus.
    h = F("1e-5")
    d1 = (7+2*5000*h)/(1-4*h*h)
    d2 = 2*5000/(1-2*h)**2
    assert d1 < 8 and d2 < 10001
    assert (d1*d1+d2)/(1-d1*h) < 12000
    # Allowed canonical cutoff, initial covariance allowance.
    assert F("1e-28")*(1+25*10**9/F(".28")) < F("4e-9")**2
    assert F(".9999")**4 > F(".999")
    assert 3/(F("4.71")*452540942)>F("1.4e-9")
    assert seed**2/(2*F("1.4e-9")) < F("4e-27")
    assert 12/(F("4.699")*452540941)<F("5.65e-9")


def test(n_first, n_last, m, r, k, budget, cost):
    assert 1 <= m <= 7 and m+2 <= n_first <= n_last <= 5001
    assert n_first%2 == n_last%2 == m%2
    d, R, K = m+1, r*10**6, k*10**6
    assert 4*10**6 <= K <= 25*10**9
    # s_m(N)/n increases and then decreases. Its minimum is at an end.
    for n in (n_first, n_last):
        N = n-2
        s = F((N+1)*comb(N,(N+m)//2), 2**N)
        c = F("5.65e-9")*n/12
        P = F("4e-27") + seed*R/floor_root(s) + c*R**2/(2*s)
        # The seed term in an interior row must be bounded as well.
        # s >= 1/100 uniformly, with the check just below.
        assert s/n > F(1,100*n_first)
        assert 2*max(F("1e-12"), P+10*seed*R) < budget
    # Spatial estimates on each retained band.
    D = ceil_root(F(d))
    U = isqrt((9*(D+e0)*R)//(pi0*T))+1
    H = F(10*U,R*m)
    e1 = 6000*D*H/m
    e2 = 6000*D*H**2
    assert H<=F("1e-5") and e2<e0
    assert pi0*T*U*U >= 9*(D+e0)*R
    B = H*R*m*(D+e1)
    assert (D+e0)*R + B + U < K
    # A lower gain from the Gaussian integral and angular Holder bound.
    b2 = (1+e1)**2+F(".01")
    L = (1-e2)**2 - 4*pi1*T*mu**2/(7*rho*R)
    assert L>0
    L74 = floor_root(floor_root(L**7))
    pref = F(".999")**2*q*q*rho**2*floor_root(rho)/(2*pi1**3*eu*T*ceil_root(F(T)))
    gain = pref*R**2*floor_root(F(R))*L74/(m*ceil_root(b2))
    error = 2*H*q*q*U**2*(mu**2+(U+B)**2)/(4*pi0*pi0*delta)
    assert floor_root(gain)-ceil_root(error)-F("4e-9") > ceil_root(F(cost))
    assert cost>budget
    density=F("2.001e-25")*budget/F(".9999")**4
    fraction=2*density/F(".118")**2
    assert density < F("2e-13") and fraction < F("2.88e-11")
    if n_first==n_last==12:
        assert density < F("8.82e-16") and fraction < F("1.27e-13")
    print(n_first,n_last,d,'U',U,'Q below',budget,'cost above',cost)


if __name__=='__main__':
    common()
    for row in rows:
        test(*row)
