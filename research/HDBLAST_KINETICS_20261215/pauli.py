"""Exact capacity tests for lepton assignments to the same unordered pairs."""
from fractions import Fraction as F
from math import factorial

C = F('.000663201231')
G = F('.00000051')
H = F('.01')
B0, B1 = F('1.477'), F('1.478')
L0, L1 = F('.00005'), F('.000050006')
W0 = F('.49989')
MAX = 7_460_000
LOG = F('9.2104')
A = MAX*4*C*LOG/(3*W0)


def mean_limit(t):
    return 40*B1/12 * 2*C*t*t/(W0*L0**2)


def lower(t, low, high):
    # e^t L < low throughout. The bound on exp(-b/k)/k^2 is
    # smallest at the high endpoint when b/low < 2.
    assert L1/(1-t) < low < high < F('.5')-L1
    b = F(3,5)*A*t**3
    assert b/low < 2
    exp_low = sum((-b/high)**j/factorial(j) for j in range(8))
    assert exp_low > 0
    result = 40*B0/12 * 4*C*t*t*(1-2*t)*exp_low/high**2
    print('time, momentum range, lower mean', *map(float,(t,low,high,result)))
    return result


def main():
    kappa2 = F('.9996')
    assert (1-4*L1)**2 < kappa2 < (1-4*L0)**2
    assert (1-4*L1)/2 > W0
    assert sum(LOG**j/factorial(j) for j in range(61)) > (F('.5')-L0)/L0
    assert 160*B1/(20*F('3.14159')*G*(1-H/2)) < MAX

    # Upper bound on the state average, not on each occupied flavour.
    early = mean_limit(F('.000437'))
    assert early < F('.999')
    print('Before or at .000437, upper mean',float(early))
    assert lower(F('.00048'),F('.00005005'),F('.0000501')) > F('1.019')
    assert lower(F('.0008'),F('.0000501'),F('.000054')) > F('1.43')
    narrow = lower(F('.0008'),F('.0000501'),F('.0000502'))
    assert narrow > F('1.57')
    assert (1-F('.36'))*narrow > 1
    assert 3*(2*narrow-1) > F('6.42')

    # For the forward law 2s the mean stays small even with zero loss.
    hard = 40*B1/12 * 4*C*H**2/(W0**2*4*L0)
    assert hard < F('.0262') and 12*hard < F('.314')
    print('Forward law upper mean, sum',float(hard),float(12*hard))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    main()
