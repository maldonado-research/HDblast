"""Check the finite contact preparation and matching estimates."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit('Run without -O.')


def main():
    K, R = 25*10**9, 10**6
    q, pi, mu, lam = F('.303'), F('3.141'), F('.28612'), 452540941
    eps = F('2.001e-25')
    assert 13 < F('3.61')**2
    a = F('2.92e-14')
    assert mu*F('.000046')/lam < a
    b = F('4e-12')
    assert F('3.61e-12') + mu*(1000+2*F('.000046')**2)/lam**2 + 3*a*a/F('.28') < b
    assert a + b/(2*R) < F('3e-14')
    # e>2.718, exp(.2)>1.2. asinh(x)<log(2x+1) for x>0.
    assert 2*K/F('.28')+1 < F('2.718')**26
    assert q*q*F('3e-14')**2*26/(8*pi**2) < F('3e-29')
    assert F(K,R) < F('2.718')**10 * F('1.2')
    factor = q*q*F('10.2')/(4*pi**2)
    assert factor < F('.024') and factor*b < F('1.1e-13')
    assert (12*F('3.17e-18')/(F('4.699')*lam)+factor*b)/F('.96') < F('1e-12')

    assert q*q*K/(4*pi**2) < 6*10**7
    assert eps*(6*10**7) < F('1.3e-17') and eps*factor < F('5e-27')
    assert 20*F('1.3e-17') + 2*F('5e-27') < F('1e-15')
    assert (F('.024')/F('.96'))**2 + F('1e-15')**2 < F('.026')**2
    print('Checked initial graph energy, acceleration box and contraction factor.')


if __name__ == '__main__':
    main()
