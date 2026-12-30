"""Global Gibbs and local parity tests for the 15 saved full-reserve releases."""
import argparse
import csv
from fractions import Fraction
from math import asin, exp, expm1, fsum, log, log1p, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT = HERE.parent / 'HDBLAST_SUPPLY_20261230'
PUMP = {'pilot':63, 'time':63, 'mesh':63, 'middle':79, 'shift':79}
FULL = tuple((n,n*n) for n in range(1,5))
RADIAL = tuple((2*n,1) for n in range(1,5))
EPS = .10


def read(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


def log_partition(levels, b):
    return -fsum(g*log1p(-exp(-b*n)) for n,g in levels)


def mean(levels, b):
    return fsum(g*n/expm1(b*n) for n,g in levels)


def match(levels, E):
    lo, hi = .01, 10.
    assert mean(levels,lo)>E>mean(levels,hi)
    for _ in range(70):
        mid = .5*(lo+hi)
        if mean(levels,mid)>E:
            lo = mid
        else:
            hi = mid
    assert abs(mean(levels,mid)-E) < 1e-11
    return mid, log_partition(levels,mid)


def multiplicities(levels, limit=160):
    # Integer coefficients of product (1 - x**n)**(-g).
    count = [1]+[0]*limit
    for n,g in levels:
        for _ in range(g):
            for k in range(n,limit+1):
                count[k] += count[k-n]
    # Check independently by logarithmic differentiation.
    for k in range(1,limit+1):
        assert k*count[k] == sum(n*g*count[k-j] for n,g in levels
                                  for j in range(n,k+1,n))
    return count


def capacity(count, b, logz, N):
    # Sum the N largest eigenvalues and locate the first rank reaching 90%.
    weight = [exp(-b*k-logz) for k in range(len(count))]
    assert abs(fsum(c*p for c,p in zip(count,weight))-1) < 1e-12
    assert abs(fsum(k*c*p for k,(c,p) in enumerate(zip(count,weight)))
               - mean(FULL,b)) < 1e-10
    top, cumulative, used = 0., 0., 0
    for k,(c,p) in enumerate(zip(count,weight)):
        top += min(max(0,N-used),c)*p
        if cumulative+c*p >= 1-EPS:
            assert used >= N
            # Exact integer bisection within a degenerate energy shell.
            lo,hi = 0,c
            while lo+1 < hi:
                i = (lo+hi)//2
                if cumulative+i*p >= 1-EPS:
                    hi = i
                else:
                    lo = i
            assert cumulative+(hi-1)*p < 1-EPS <= cumulative+hi*p
            return 1-top, used+hi, k
        cumulative += c*p
        used += c
    raise ValueError('Insufficient energy shells')


def verify_capacity(decimal_energy, count, need, k):
    """Bracket x=exp(-beta) rationally and certify both sides of the 90% cutoff."""
    target = Fraction(decimal_energy)
    lo,hi = Fraction(0),Fraction(1)
    for _ in range(90):
        x = (lo+hi)/2
        if sum(n*g*x**n/(1-x**n) for n,g in FULL)<target:
            lo = x
        else:
            hi = x
    # Top-rank probability decreases with x, including a partly filled shell.
    def cumulative(x, last):
        return (sum(c*x**i for i,c in enumerate(count[:k]))+last*x**k) * (
            (1-x)*(1-x**2)**4*(1-x**3)**9*(1-x**4)**16)
    last = need-sum(count[:k])
    assert 1<=last<=count[k] and EPS==.10
    assert cumulative(lo,last-1)<Fraction(9,10)<=cumulative(hi,last)


def test(row, moments, count):
    key = row['run']
    N = PUMP[key.split('_')[0]]
    E, purity = (float(row[name]) for name in ('free','purity'))
    assert float(row['norm'])<1e-10 and 1/N < purity < 1
    assert sorted(int(r['n']) for r in moments)==[1,2,3,4]
    parts = []
    for r in moments:
        n = int(r['n'])
        Q,P = map(float,(r['Q'],r['P']))
        energy = n*n*(P+n*n*Q-n)/2
        assert abs(energy-float(row['E'+str(n)]))<1e-10
        parts.append(energy)
    assert abs(sum(parts)-E)<1e-8
    b,z = match(FULL,E)
    bs,zs = match(RADIAL,E)
    w = exp(log_partition(RADIAL,b)-z)
    rank_gap, need, shell = capacity(count,b,z,N)
    verify_capacity(row['free'],count,need,shell)
    # Largest marginal eigenvalue >= purity. Spread the rest uniformly.
    cap = -purity*log(purity)-(1-purity)*log((1-purity)/(N-1))
    ds = bs*E+zs-cap
    df = b*E+z-cap
    ts = purity-exp(-zs)
    assert 0<ts<1 and df>ds>0
    R,eta,readout = (float(row[name]) for name in ('Rend','etaEnd','readAt'))
    time = asin(8/(sqrt(17)*R))-(readout-eta)
    assert readout>eta and 0<time<.5
    odd = 1/(1+exp(b))
    angle = asin(sqrt(odd-EPS))
    return dict(run=key,E=E,pumpRankMax=N,purity=purity,beta=b,betaRadial=bs,
                radialWeight=w,traceFullMin=1-w,traceRadialMin=ts,
                entropyMax=cap,relativeFullMin=df,relativeRadialMin=ds,
                traceRankMin=rank_gap,rank90=need,shell90=shell,
                oddGibbs=odd,timeMax=time,actionOddMin=angle,
                meanOddCouplingMin=angle/time)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',nargs='?',type=Path,default=DEFAULT)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    runs = read(args.source/'results.csv')
    raw = read(args.source/'moments.csv')
    keys = {f'{tag}_{case}' for tag in PUMP for case in ('disabled','centered','offset')}
    assert len(runs)==15 and len(raw)==60 and {r['run'] for r in runs}==keys
    count = multiplicities(FULL)
    results = [test(row,[r for r in raw if r['run']==row['run']],count) for row in runs]
    out = HERE/'thermal.csv'
    if args.write:
        with out.open('w',newline='') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(results[0]),lineterminator='\n')
            writer.writeheader()
            writer.writerows(results)
    for old,new in zip(read(out),results,strict=True):
        assert old.keys()==new.keys()
        for field,v in new.items():
            if isinstance(v,str):
                assert old[field]==v
            elif isinstance(v,int):
                assert int(old[field])==v
            else:
                assert abs(float(old[field])-v)<1e-9
    for field in list(results[0])[1:]:
        values = [r[field] for r in results]
        print(field,min(values),max(values))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    main()
