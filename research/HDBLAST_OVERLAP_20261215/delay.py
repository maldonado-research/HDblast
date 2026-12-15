"""Delayed conversion of net visible energy. Exact tests with a decimal audit."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path
import runpy

# Minimum exchange per e-fold, upper and lower levels in units of 10^-6.
CASES = [('31', 4670, 4100), ('1', 1990, 1930), ('.01', 630, 627),
         ('.0001', 199, 198), ('1e-7', '35.4', 35)]
END = F('.01')
split, audit = [runpy.run_path(str(Path(__file__).with_name(name)))
                for name in ('split.py', 'split_check.py')]


def early(rate):
    b = F('.0002')*rate*(1-rate*END/4)
    assert 0 < rate <= 60
    return b*END**3


def barrier(bath, spread, high, low):
    assert 0 < low < high and (high/F('.54'))**4 < bath
    mass = (1-spread/2)/100
    loss = F('.00138')*8*high**6*120*F(22,7)/(16*F('.99979')**3*mass**3)
    assert loss < 4*high**3*(high-low)/F('.541')**4

    def multiplier(a):
        return 1+54*(1+spread/2)*F('1e-6')*(F('.708')/mass+a/(8*low))

    return multiplier


def main():
    # Independently of the bath temperature, sum G + G/2 over three blocks.
    extra = 3*F(3,2)*F('1.206e-6')*END/(20*F('5.1e-7')*(1-END)**2)
    assert extra < F('.00543') < F('.006')
    assert F('.54')**4 < 90*160*F('1.477')/(F('106.75')*24*F(22,7)**4)
    required = (F('.0054')/F('.54'))**4
    assert required == F('1e-8')
    assert early(31) == F('5.7195e-9') > (F('.00467')/F('.54'))**4
    z = 200*(END-F('.008'))
    assert F('.00060')*F('.008')**2*z/(1+z) > required
    assert 31*F('.00072')*END/(3*F('.0006')) == F('.124')
    # Sibling replays establish the other unchanged input inequalities.
    proof = {}
    for _, tag in audit['ROWS']:
        if tag not in proof:
            proof[tag] = split['inject'](F(tag))
            assert F(audit['budget'](D(tag))) == proof[tag]
    expected = [[113,221,409,1648,11554,74175], [108,206,373,1327,8611,54939],
                [96,177,311,964,5528,35076], [80,143,248,715,3497,22131],
                [55,98,170,485,1752,11069]]
    for (label, hi, lo), row in zip(CASES, expected, strict=True):
        bath = early(F(label))
        if label == '31':
            wide = barrier(bath, F('.1'), F('.00467'), F('.00375'))
            assert wide(30) < F(6,5)
        k = barrier(bath, F('1e-4'), F(str(hi))/10**6, F(str(lo))/10**6)
        assert k(16) < F(21,5)
        ends = []
        for power, tag in audit['ROWS']:
            u = proof[tag]

            def exact(a):
                return split['tests'](a, u, k(a)/10**power)

            left, right = 16, 32
            assert any(exact(left))
            while any(exact(right)):
                left, right = right, 2*right
            while right-left > 1:
                mid = (left+right)//2
                if any(exact(mid)):
                    left = mid
                else:
                    right = mid
            for a in (left, right):
                scale = D('.0000540027')*(D('.708')/D('.0099995')+125000*a/D(str(lo)))
                independent = audit['thresholds'](a,D(u.numerator)/u.denominator,(1+scale)/10**power)
                assert exact(a) == independent
                assert any(independent) == (a == left)
            ends.append(left)
        assert ends == row
        print(label, *ends)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with localcontext() as context:
        context.prec = 60
        main()
