"""Check the extension in routing.md using the sibling delayed-bath proof."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import runpy


def main():
    # Cold h=(1,2), off-diagonal squared rate 8/9.  The matrix R
    # is positive, but the (unnormalized) projected value 1/4-r is negative.
    assert F(1,4)**2 < F(8,9) < 1
    study = Path(__file__).resolve().parent.parent / 'HDBLAST_OVERLAP_20261215'
    delayed = runpy.run_path(str(study / 'delay.py'))
    assert sum(F(1, factorial(k)) for k in range(6)) > F('2.7')
    assert F('1.54')**2 > F(4,3)**3
    cost = F('.00138')*F('2.6')*F('1.54')*2*F('.541')/(F('2.7')*F('.0095'))
    loss_ceiling = F('.24')
    print('Uniform early inverse coefficient ceiling', float(cost))
    assert cost < loss_ceiling
    # Tighten the lower bound, keeping every subsequent test unchanged.
    end = F('.01')
    for label,hi,lo in delayed['CASES']:
        l = F(label)
        lower = F('.0002')*l*(1-(l+loss_ceiling)*end/4)*end**3
        high = F(str(hi))/10**6
        assert lower > (high/F('.54'))**4
        k = delayed['barrier'](lower, F('.0001'), high, F(str(lo))/10**6)
        assert k(16) < F(21,5)
        if label == '31':
            assert lower == F('5.71578e-9')
            assert delayed['barrier'](lower,F('.1'),high,F('.00375'))(30)<F(6,5)
        print(label, float(lower), float(F('.54'))*float(lower)**.25)
    elapsed = end-F('.008')
    standby = F('.0006')*F('.008')**2 * 200*elapsed/(1+(200+loss_ceiling)*elapsed)
    assert standby > F('1e-8')
    print('Standby',float(standby))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
