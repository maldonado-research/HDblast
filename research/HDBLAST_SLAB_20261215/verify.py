"""Rational bounds for a static source. Recomputes the reference pulse enclosures."""
from fractions import Fraction as F
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent/'HDBLAST_BAND_20261215'))
import bounds


def analytic():
    K = 2**14  # worst endpoint
    m, M = F(999, 1000), F(1001, 1000)
    assert m*m <= 1-F(15, K) and M*M >= 1+F(15, K)
    eta = F(101, 100)
    assert eta*eta > M/m
    rho = 3/(4*m*m)
    assert eta*rho < 1 and (1+eta)*rho < 2
    assert 4+F(K, K*K-1) < 5 and 1+F(K*K, K*K-1) < 3
    # Two orthogonal parts of B_1^2 psi.
    assert F(5, 2)**2+2*F(17, 8)**2 < 4**2
    assert F(99, 70)**2 > 2
    assert F(49, 5)*(4+2*F(99, 70))/(4*m**3) < 17
    assert (5+17)**2+3**2 < 23**2
    d = F(23, K)
    h = F(81, 32)
    a = F(17, 1000)
    assert F(208, 1000)**2 > h*a
    werr = (2*F(208, 1000)+F(1, 16))*d+h*d*d
    assert werr < F(69, 100000)
    assert F(49, 8)-F(2, 8)-3 == F(23, 8)
    # At K = E = 5 test the interior channel with pi^2 < 10 and sqrt(2) > 7/5.
    assert 10/(20*F(97, 10)**2)-F(7, 5)-F(1, 16) < -F(9, 8)
    assert -F(13, 4)+F(81, 8) > 5
    return d, F(69, 100000)


def prove():
    d, err = analytic()
    bounds.budget()
    rows = bounds.Family(F(1, 8)).sample()
    bounds.certify(F(1, 8), rows, verbose=False)
    for row in rows:
        for (omega, phase, ell), (_, _, a, _) in row.items():
            if omega == 8:
                assert a+bounds.PAD < F(17, 1000)

    # Mean w = -mean source kinetic change / 4. Signs in the band certificate.
    assert F('.004')-err > 0 and -F('.0056')+err < 0
    assert F('.0052')-2*err > 0 and F('.063')-2*d > 0
    for p in (F('.26'), F('.29')):
        high_a = 2*(1-p)*(F('.005')+err)+p*(F('-.035')+err)
        low_b = 2*(1-p)*(F('.004')-err)+p*(F('-.014')-err)
        assert high_a < 0 < low_b
        print('p', float(p), 'A upper, B lower per filling', float(high_a), float(low_b))
    print('Source test passed. Pulse mean work error / 4 below', float(err))
    print('Both directions, density zero ordering, low-energy bound and split verified.')


if __name__ == '__main__':
    prove()
