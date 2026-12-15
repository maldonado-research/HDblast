"""Exact bounds on inverse energy loss and the shared-channel comparison."""
from fractions import Fraction as F
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
split = runpy.run_path(str(ROOT/'split.py'))
mu, eta, g = F('.01'), F('.0001'), F('5.1e-7')
b0, k0 = F('1.477'), F('.99979')
tc0, tc1 = F('.53'), F('.541')
wide, small = F('.1'), F('.0001')
settings = {wide:(F('.005'),F('.00375')), small:(F('.0054'),F('.0041'))}


def ceiling(a, delta):
    low = mu*(1-delta/2)
    width = 54*eta*mu*(1+delta/2)
    return 5*width*(F('.708')/low + a/(8*settings[delta][1]))


def barrier(delta):
    high, low = settings[delta]
    mass = mu*(1-delta/2)
    assert 2*eta*mu**2*F('1.001')/(b0*g*20) < F('.00138')
    assert high > low > 0 and (high/tc0)**4 < F('6e-8')
    cost = F('.00138')*8*high**6*120*F(22,7)/(16*k0**3*mass**3)
    necessary = (high**4-low**4)/tc1**4
    assert cost < necessary
    assert F('.708')**2 > F(1,2)
    assert F('2.4e-6') < F('.006')
    print('Spread ceiling, inverse loss ceiling, necessary loss',
          float(delta),float(cost),float(necessary))


def endpoint(power, budget):
    delta = F(1,10**power)

    def ok(a):
        kd = (1+ceiling(a,small)/5)*delta
        return any(split['tests'](a,budget,kd))

    lo, hi = 16, 32
    assert ok(lo)
    while ok(hi):
        lo, hi = hi, 2*hi
    while hi-lo > 1:
        mid = (lo+hi)//2
        if ok(mid):
            lo = mid
        else:
            hi = mid
    assert ok(lo) and not ok(hi)
    return lo


def main():
    for maximum in settings:
        barrier(maximum)
    assert ceiling(30,wide) < 1 and ceiling(16,small) < 16
    split['wide_tests']()
    split['verify_constants']()
    inputs = split['ROWS']
    budgets = {p:split['inject'](F(p)) for p in dict.fromkeys(r[1] for r in inputs)}
    for power,tag,_,_ in inputs:
        a = endpoint(power,budgets[tag])
        print('Thermal model',power,a,float(ceiling(a,small)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
