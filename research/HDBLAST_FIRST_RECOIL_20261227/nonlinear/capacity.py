"""Rational checks of thermal power alone. Run python3 -IB capacity.py."""
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, isqrt

if not __debug__:
    raise SystemExit("Enable assertions")


def exp_bounds(x):
    assert 0 <= x <= 3
    lo = sum(x**j/factorial(j) for j in range(45))
    return lo, lo+x**45/factorial(45)/(1-x/46)


def roots(x):
    z = 10**18
    k = isqrt(x.numerator*z*z//x.denominator)
    return F(k, z), F(k+1, z)


# Surface targets, time average including the full ramp, then peak.
e = F('1.8')
a, A = roots(1+e*e)
b, B = roots(1+e*e-8/e**2)
s, S = (a-B)/(2*e), (A-b)/(2*e)
g, G = 3*a/e-e/a, 3*A/e-e/A
lo = g/(8+(G/s-8)*exp_bounds(G/20)[1])
hi = G/(8+(g/S-8)*exp_bounds(g/20)[0])
assert 16*lo > G
avg = (10*(s-hi), 10*(S-lo))
peak = (lo*(g-8*hi), hi*(G-8*lo))
print("Mean, peak", float(avg[0]), float(peak[0]))
I = 24*sum(F(1,j**5) for j in range(1, 401))
Ihi = I+F(6,400**4)
pi = F("3.141592653589793238")
I1 = pi**2/6
I1hi = (pi+F(1,10**18))**2/6


@cache
def sums(n, j):
    # Sum of t**j over positive integers through n.
    if j == 0:
        return n
    v = (n+1)**(j+1)-1-sum(comb(j+1,k)*sums(n,k) for k in range(j))
    assert v % (j+1) == 0
    return v//(j+1)


def prefix(N, D):
    # Bound F(n/D) by integrating the alternating expansion. F is 1-Lipschitz.
    assert 3 <= N < D/3
    terms = [(1,-1),(2,F(1,4)),(3,-F(1,36)),(5,F(1,3600)),
             (7,-F(1,211680)),(9,F(1,10886400))]
    out = sum((sums(N,j+2)-1)*F(c)/D**j for j,c in terms)
    width = F(sums(N,11)-1,10886400*D**9)
    return ((I1*(sums(N,2)-1)+out-width)/D**2,
            (I1hi*(sums(N,2)-1)+out+F(sums(N,1)-1,D))/D**2)


def at(y):
    # Bound g(y) and its integrated upper tail by positive exponential sums.
    assert 2 < y < 3
    low, high = exp_bounds(y)
    z = 10**22
    zlo = F(z//high, z)
    zhi = F(z//low+1, z)
    def partial(r):
        return sum(r**i*(i*y+1)/i**2 for i in range(1, 23))
    return (y/(high-1),y/(low-1),partial(zlo),
            partial(zhi)+zhi**23*(y+1)/(1-zhi))


def run(theta, cutoffs, counts, centre):
    D = int(e*theta)
    C = 800*F(theta,10**6)**5
    k,K = 3*C/(Ihi*D), 3*C/(I*D)
    eps = F(1,D**2)
    low,high = F('2.64290798'),F('2.64290801')
    gl,gh,fl,fh = at(low)
    assert 2*low*fl > (low**2+eps)*gh
    g2,h2,f2,t2 = at(high)
    assert 2*high*t2 < (high**2+eps)*g2
    ceiling = K*(high**2+eps)*fh
    assert K*2*eps*I1hi < ceiling
    for target,N,count in zip((avg,peak),cutoffs,counts):
        lower,upper = target
        under = K*prefix(N-1,D)[1]
        over = k*prefix(N,D)[0]
        assert under < lower < upper < over
        assert (count-1)*ceiling < lower
        first = centre-count//2
        last = first+count-1
        # Concavity of log power over this block in y. Bound both ends.
        endpoint = []
        for n in (first,last):
            y = F(n,D)
            endpoint.append(k*y*y*at(y)[2])
        assert count*min(endpoint)>upper
        print(theta, N, "prefix brackets", float(under), float(over),
              "minimum count", count, "attaining block", first,last,
              "block lower",float(count*min(endpoint)))
    print("per index below",float(ceiling))


run(1410000, (176806,224476), (244,495),6707700)
run(680000, (295156,377560), (4509,9148),3234919)
