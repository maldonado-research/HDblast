"""Independent numerical replay for split.py. Python standard library only.

Use direct exponential polynomials, Boole quadrature and the energy and
feedback inequalities before cubing or squaring. The proof uses split.py.
"""
from decimal import Decimal as D, localcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from pathlib import Path
import runpy


TICK = D('1e-8')
BETA0, BETA1 = D('1.477'), D('1.478')
MASS = D('0.0099995')
KAPPA_LO = D('0.99979')
EPS = D('2.01e-8')
ROWS = [(4, '.26'), (5, '.032'), (6, '.009'), (8, '.0061'),
        (10, '.0061'), (12, '.0061')]
CAPS = ['0','0.1','1','4','16']


def down(x):
    return x.quantize(TICK, rounding=ROUND_FLOOR)


def up(x):
    return x.quantize(TICK, rounding=ROUND_CEILING)


def budget(pre):
    # t = a^(3/2). Independently recompute the occupied count and retain
    # the same directed roundings as the rational calculation.
    count, volume = D(0), D(0)
    for index in range(65, 4097):
        t = D(index)/64
        total = (t*t-1)/(240*BETA0)
        step = total-volume
        volume = total
        field = 399-(1+EPS)*(count+160*step)/2
        assert field > 0
        z = BETA0*field/(20*t)
        survival = 1/sum(z**j/D(factorial(j)) for j in range(9))
        create = down(((1-survival)*(154-pre)).sqrt())
        block = up((survival*pre).sqrt())
        add = max(D(0), create-block)**2
        count = down(count+step*KAPPA_LO**3*BETA0/BETA1*add)
    return down(count-D('3.007')*volume)


@lru_cache(None)
def integral(A, kind):
    # The integrands are polynomials of degree at most four on each piece.
    # Integrate with exact rational nodes and weights.
    def rate(a):
        if kind == 'mass':
            return 2*a
        if kind == 'refill':
            return 3*a*a
        radius = min(a,16) if kind == 'early' else a
        return 15*a*a*(radius*radius-1)

    total = F(0)
    for left, right, floor in [(1,6,20),(6,10,46),(10,12,58),(12,16,60),(16,A,60)]:
        if left >= A:
            break
        width = min(A,right)-left
        block = sum(w*rate(left+F(j*width,4))
                    for j,w in enumerate((7,32,12,32,7)))
        total += F(width*20,90*floor)*block
    return D(total.numerator)/D(total.denominator)


def thresholds(A, initial, kd):
    checks = []
    for kind, constant in [('early',D('.0049')), ('mass',5013)]:
        remaining = initial-constant*kd*integral(A,kind)
        if remaining <= 0:
            checks.append(False)
            continue
        # Fill the lowest momenta, compute the radius, then the length of
        # the energy vector. The common factor kappa cancels in the radius.
        radius = (3*BETA0*160*remaining/(2*157))**(D(1)/3)
        momentum = 3*radius*remaining/8
        energy = ((MASS*A*remaining)**2+momentum**2).sqrt()
        checks.append(energy >= 4*A)
    feedback = MASS.sqrt()*initial**D('1.5')-200520*kd*D(A)**D('1.5')
    checks.append(feedback >= 8/MASS)
    return tuple(checks)


def endpoint_cost(delta):
    span = delta/(1-delta/2)
    return D('.006')+span*(D('2.25')+6*(D('.786')+span/4))


def check_inputs():
    for delta, tolerance in [(D('.1'),D('2.1e-5')), (D('.0001'),EPS)]:
        for sign in (-1,1):
            energy = (D('.9996')+4*D('.01')**2*(1+sign*delta/2)**2).sqrt()
            assert abs(energy-1) < tolerance
        for A, floor in [(6,46),(10,58),(12,60)]:
            # Integrate the pointwise lower bound for J by Simpson's rule.
            def field(a):
                return 399-(1+tolerance)*(a**3-1)/(3*BETA0)
            lower = 399+(A-1)*(field(D(1))+4*field(D(A+1)/2)+field(D(A)))/6
            assert lower > floor**2

    for power, pre in ROWS:
        delta = D(10)**(-power)
        cost = D('.59')*D('.0001')*delta*integral(16,'refill')
        cost *= D('4.2')/(20*D('5.1e-7')*KAPPA_LO*16)
        assert cost+endpoint_cost(delta) < D(pre)
    wide_eps = D('2.1e-5')
    for power,A in [(1,12),(2,19),(3,30)]:
        delta = D(10)**(-power)
        rest = D('.01')*(1-delta/2)
        loss = (3+endpoint_cost(delta))*(A**3-1)/(240*BETA0)
        loss += D('.00515')*delta*D('1.2')*integral(A,'all')
        # Minimum weighted energy margin over nonnegative remaining J
        # occurs at J=0 since its coefficient is positive.
        assert 1-2*rest/(1+wide_eps) > 0
        assert rest*(2*399/(1+wide_eps)-loss) > D('.01')*399


def main():
    study = runpy.run_path(str(Path(__file__).with_name('split.py')))
    check_inputs()
    computed = {}
    for _,tag in ROWS:
        if tag not in computed:
            computed[tag] = budget(D(tag))
            assert F(computed[tag]) == study['inject'](F(tag))
    comparisons = 0
    for power,tag in ROWS:
        initial = computed[tag]
        for cap in CAPS:
            kd = (1+D(cap)/5)*D(10)**(-power)
            end = study['last'](F(initial), F(kd))
            for A in (end,end+1):
                checks = thresholds(A,initial,kd)
                assert any(checks) == (A == end)
                assert checks == study['tests'](A,F(initial),F(kd))
                comparisons += 1
    print('Checked split energies, expansion floors, pre-jump and wide-grid margins.')
    print('Matched',len(computed),'injection budgets and',comparisons,
          'deadline and successor comparisons.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with localcontext() as context:
        context.prec = 60
        main()
