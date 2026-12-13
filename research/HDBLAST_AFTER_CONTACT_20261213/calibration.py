"""Additional rational margins for calibration.md. See history, sensitivity and refine."""
from fractions import Fraction as F
from math import factorial


def exponential(x):
    terms = [x**i/factorial(i) for i in range(24)]
    return sum(terms), sum(terms)+terms[-1]*x/(24-x)


def main():
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    q = F('.303')
    a0, a1 = [q**2/(6*p*p) for p in (F('3.142'),F('3.141'))]
    # Bounds on log K and on asinh(K/mu)-log K from the adjacent checks.
    assert F('2.72')**15 < 4*10**6 < 25*10**9 < F('2.718')**24
    small = (F('.28612')/(4*10**6))**2
    assert exponential(F('1.9444'))[1] < 2/F('.28612')
    assert exponential(F('1.9446'))[0] > (2+small)/F('.28611')
    # 1-small < x < 1 and the electric polynomial -x + x^3/6 is decreasing.
    assert a0*(15+F('1.9444')-F(4,3)) > F('.023')
    assert a1*(24+F('1.9446')-F(5,6)+small) < F('.04')
    dmin, dmax = F('.001698'), F('.001748')
    assert dmin == F('.001722')-F('.000024')
    assert dmax == F('.001724')+F('.000024')
    assert 100*dmin == F('.1698') and 100*dmax == F('.1748')
    assert 100*(dmin-F('.001942')) == -F('.0244')
    assert 100*(dmax-F('.001939')) == -F('.0191')
    assert 100*F('.000024') == F('.0024')
    assert F('.323')*exponential(dmax/a0)[1] < 1
    assert F('.335')*exponential(dmin/a1)[0] > 1
    assert 1+F('.001722')-F('.001942') > F('.9997')
    print('Verified both static counterterms and the uncompensated zero interval.')


if __name__ == '__main__':
    main()
