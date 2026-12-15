"""Independent cooling replay. Run with python3 -I -B cooling_check.py.

Uses split_check.py for direct energy and feedback comparisons, then
checks all three inequalities against rational split.py at each boundary.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import runpy


def cap(a, spread=F('1e-4'), floor=F('.0041')):
    low, high = [(1+sign*spread/2)/100 for sign in (-1, 1)]
    return 5*54*high/10000*(F('.708')/low+a/(8*floor))


def barrier(spread, upper, lower, deadline, limit):
    mass = (1-spread/2)/100
    assert F('.53')**4 * F('6e-8') > upper**4
    # Angular integral of (sin x cos x)^2 from 0 to pi/2 is pi/16.
    angular = F(22, 7)/16
    loss = F('.00138') * (2*upper/F('.99979'))**3 * (upper/mass)**3
    loss *= factorial(5)*angular
    headroom = (upper**4-lower**4)/F('.541')**4
    assert loss < headroom
    end_cap = cap(deadline, spread, lower)
    assert end_cap <= limit
    print('Spread', float(spread), 'loss', float(loss), 'headroom', float(headroom),
          'cap at', deadline, float(end_cap))


def main():
    proof, replay = [runpy.run_path(str(Path(__file__).with_name(name)))
                     for name in ('split.py', 'split_check.py')]
    assert F('.708')**2 > F(1, 2)
    barrier(F('.1'), F('.005'), F('.00375'), 30, 1)
    barrier(F('1e-4'), F('.0054'), F('.0041'), 16, 16)
    for power in [1,2,3]+[p for p,_ in replay['ROWS']]:
        delta = F(1,10**power)
        assert F(3,4)*delta/(1-delta/2)+F('2.4e-6') < proof['correction'](delta)
    replay['check_inputs']()
    budgets = {}
    ends = [113, 221, 409, 1648, 11554, 74175]
    for (power, tag), expected in zip(replay['ROWS'], ends, strict=True):
        if tag not in budgets:
            budgets[tag] = replay['budget'](D(tag))
            assert F(budgets[tag]) == proof['inject'](F(tag))
        u = budgets[tag]

        def direct(a):
            g = D('5.40027e-5')
            kd = (1+g*(D('.708')/D('.0099995') + a/D('.0328')))/10**power
            return replay['thresholds'](a,u,kd)

        lo, hi = 16, 32
        assert any(direct(lo))
        while any(direct(hi)):
            lo, hi = hi, 2*hi
        while hi-lo > 1:
            mid = (lo+hi)//2
            if any(direct(mid)):
                lo = mid
            else:
                hi = mid
        assert lo == expected
        for a in (lo, hi):
            kd = (1+cap(a)/5)/10**power
            verdict = proof['tests'](a,F(u),kd)
            assert direct(a) == verdict
            assert any(verdict) == (a == lo)
        print(f'1e-{power}', lo, hi, float(cap(lo)), direct(lo))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with localcontext() as context:
        context.prec = 60
        main()
