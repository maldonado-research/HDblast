"""Distribution-free parity test with independent losses and Poisson backgrounds."""
from fractions import Fraction as Q
from math import ceil, comb
from pathlib import Path
import csv

lo,hi = Q(64,10),Q(66,10)


def bounds(eta,leak,dark):
    assert Q(1,2)<eta<=1 and 0<=leak<=1 and 0<=dark<=Q(1,10)
    a=2*eta-1
    def line(k):
        return a**6+(k-6)*(a**8-a**6)/2
    assert line(0)<=1 and line(hi)==(7*a**6+3*a**8)/10
    assert all(line(n)<=a**n for n in range(0,100,2))
    t=2*dark
    noise=1-t+t*t/2-t**3/6
    parity=line(hi)-2*leak
    if parity>0:
        parity*=noise
    return (1-parity)/2,(1-1/(1+eta*lo))/2


def audit():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    with Path(__file__).with_name('thermal.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['stage']=='final' and
              r['run'] in ('B10b1_two','B10b1_larger','B10b1_wide')]
    assert len(rows)==3 and all(lo<=Q(r['free'])<=hi for r in rows)
    # Cross-check by explicitly summing odd binomial coefficients.
    for i in range(51,101):
        eta=Q(i,100)
        p=lambda n: sum(comb(n,j)*eta**j*(1-eta)**(n-j) for j in range(1,n+1,2))
        # For zero leakage the extremal two-point mixture attains the upper bound.
        high,low=bounds(eta,0,Q(0))
        assert (7*p(6)+3*p(8))/10==high
        # A thermal oscillator of frequency 2 and mean occupation 3.2 is extremal.
        z=Q(16,21)
        assert (1-(1-z)/(1-z*(1-2*eta)))/2==low
    for i in [880,890,900,925,950,990,1000]:
        high,low=bounds(Q(i,1000),Q(1,100),Q(1,10))
        gap=low-high
        # 3 > log(20). Round sample counts up.
        n=ceil(6/gap**2) if gap>0 else None
        print(i,'per thousand',float(high),float(low),float(gap),n)
        if i==950:
            assert high<Q(30305,100000) and low>Q(42937,100000)
            assert gap>Q(1263,10000) and n==376
            # Monotone binomial tails at conservative rational endpoints.
            def cdf(v):
                return sum(comb(158,j)*v**j*(1-v)**(158-j) for j in range(58))
            fp=1-cdf(Q(30305,100000))
            fn=cdf(Q(42937,100000))
            assert max(fp,fn)<Q(1,20)
            print('158 trials with threshold 58',float(fp),float(fn))
        if i==900:
            assert gap>Q(135,10000)
        if i==890:
            assert gap<0


if __name__=='__main__':
    audit()
