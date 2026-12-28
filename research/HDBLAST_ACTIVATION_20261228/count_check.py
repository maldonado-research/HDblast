"""Cross-check the energy and count cuts by direct high-precision convolution."""
from csv import DictReader
from decimal import Decimal as D, localcontext
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def direct(levels, measure, cut):
    # Distribution through the inclusive integer cut, no conditioning on it.
    p = [D(1)] + [D(0)]*(cut//2)
    prefactor = D(1)
    for n, x in levels:
        a = D(n*n)/2
        prefactor /= (1+x).sqrt()**(n*n)
        q = x/(1+x)
        step = n if measure == 'E' else 1
        new = p.copy()
        group = D(1)
        for k in range(1,(len(p)-1)//step+1):
            group *= (a+k-1)*q/k
            for j in range(k*step,len(new)):
                new[j] += p[j-k*step]*group
        p = new
    return prefactor*sum(p),prefactor


def sectors_check():
    import sys
    sys.path.insert(0,str(ROOT))
    from counts import sectors
    # Enumerate totals at fixed level occupancy, counting Bose configurations.
    d, c, de = sectors()
    limit = 24
    prev = {(0,0):1}
    for n in range(1,limit+1):
        cur = {}
        for (e,k),ways in prev.items():
            for h in range((limit-e)//n+1):
                key = (e+n*h,k+h)
                cur[key] = cur.get(key,0) + ways*comb(n*n+h-1,h)
        prev = cur
    for j in range(limit//2+1):
        assert sum(v for (e,k),v in prev.items() if e == 2*j) == de[j]
        weights = [(k,v) for (e,k),v in prev.items() if e == 2*j and k % 2 == 0]
        assert sum(v for k,v in weights) == d[j]
        assert sum(k*v for k,v in weights)/d[j] == c[j]


def main():
    sectors_check()
    with (ROOT/'outgoing.csv').open() as f:
        levels = {}
        for r in DictReader(f):
            levels.setdefault((r['source'],r['factor']),[]).append((int(r['n']),D(r['occupation'])))
    with (ROOT/'counts.csv').open() as f:
        vac = {(r['source'],r['factor']): D(r['P_empty']) for r in DictReader(f)}
    errors = []
    checked = set()
    with (ROOT/'decisions.csv').open() as f:
        for r in DictReader(f):
            for label,pair in [('A_reference',('A','1.0')), ('B',('B',r['factor'])),
                               ('A_common',('A',r['factor']))]:
                observed, empty = direct(levels[pair],r['measure'],int(r['cut']))
                assert abs(empty/vac[pair]-1) < D('1e-12')
                errors.append(abs(observed - D(r[label+'_CDF'])))
                checked.add((pair,r['measure']))
    assert len(checked) == 16 and max(errors) < D('1e-12')
    print('Sector dimensions and mean counts verified through E=24')
    print('Max absolute CDF error %.3g' % max(errors))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Verification requires Python assertions')
    with localcontext() as context:
        context.prec = 60
        main()
