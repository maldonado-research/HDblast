"""Crossed return paths and a finite-band obstruction to flat complex gain.

Run with Python 3.12 and assertions. The thermal moment inputs are from the
companion common-input calculation. The arithmetic bounds use fractions.
"""
from fractions import Fraction as Q
from random import Random
from math import sqrt

if not __debug__:
    raise SystemExit('Run with assertions enabled')

A, B = Q('.00016'), Q('.00032')
DELAY = Q('2e-10')
KEEP = Q('.9999')
OMEGA = 1000
assert DELAY <= min(A, B)*(1-KEEP**2)


def verify_thermal():
    # Full thermal spectrum at fixed direction. Moments of omega/Theta.
    second, inverse_second = Q('29.4'), Q('.097')
    upper, weight_min = 1410000, Q('.99979')
    coeff, energy = Q(0), Q(0)
    for T in [A, B]:
        gamma = Q('2.5')/T
        coeff += Q('11.25')*(gamma**2+OMEGA**2)
        energy += T*(gamma**2+OMEGA**2)
    assert Q('30.25')*(1-KEEP**2)+Q('945.3125')*(1-KEEP)**2 < Q('.00606')
    for lower, power_min, store_max in [
        (680000, Q('.9827'), Q('2.45e-8')),
        (1350000, Q('.98327'), Q('1.525e-8')),
    ]:
        loss = (Q('.01212')+2*Q('945.313')*(upper*DELAY)**2*second
                +coeff*inverse_second/lower**2)
        load = Q('60.5')*DELAY+energy*inverse_second/lower**2
        assert 1-loss > power_min and load < store_max
        print('Theta >=', lower, 'uncut efficiency above', float(power_min),
              'stored per incident below', float(store_max))
    assert Q('.9827')*weight_min > Q('.9824')
    assert Q('2.45e-8')/Q('.9827') < Q('2.5e-8')
    # Supply check if a fresh, ideal aperture can be set per direction.
    for w in [Q(0), Q(1)]:
        # The aperture may pass up to .90 of the power at this ceiling.
        assert Q('.90')*Q('.9824')*(1-Q('2.5')*(Q('.003')+Q('.24')*(1-w))) > (
            w/(Q('1.01')*Q('1.1322')))


def verify_band():
    for low, high, gain in [(680000, 4000000, Q('.9806')),
                            (4000000, 22560000, Q('.951'))]:
        inverse_power = Q(1)
        store = Q('60.5')*DELAY
        angle = high*DELAY
        a = 1-KEEP+angle**2/2
        assert Q('27.5')*a < Q('2.5') and angle < 1
        for T in [A, B]:
            mu = Q('2.5')/(T*(low-OMEGA))
            # Check positive real part before squaring upper bounds.
            assert Q('27.5')*angle*mu < 1
            real = 1+Q('2.5')*mu**2+Q('30.25')*a
            imag = max(Q('2.5')*mu, Q('30.25')*angle)
            inverse_power *= real**2+imag**2
            store += T*mu**2
        assert 1/inverse_power > gain
        assert store < Q('1.4e-7')
        print('Band', low, high, 'power ratio above', float(gain),
              'storage per incident below 1.4e-7')


def verify_flat():
    # Degree n-1 with one common time port, q varies with frequency.
    n = 120000
    for frequency in [2000000, 22000000]:
        q_squared = Q(n*n-1)**3 / (Q('1.8')*frequency)**6
        assert Q('1e-8')**2 < q_squared < Q('.00005')**2
    sigma, center = 10000000, 12000000
    assert sigma**2+center**2 < 16000000**2
    p_real = 1-KEEP/(1+sigma*DELAY)
    p_mod = 1-KEEP+16000000*DELAY
    denominator = 1+Q('30.25')*p_real-Q('27.5')*p_mod*15625/sigma
    assert denominator > Q('1.063')
    high_image = 1+Q('30.25')*(1+KEEP)
    for stages, exact, error in [
        (1, Q('.01627'), Q('.00035')),
        (2, Q('.000265'), Q('.0034')),
    ]:
        assert 1/high_image**stages < exact
        gap = Q('.97')*(1-sigma*DELAY)-1/Q('1.063')**stages
        assert gap > 0 and gap**2 > 2*error
        print('Stages', stages, 'exact flat amplitude below', float(exact),
              'uniform error at .97 above', float(error))


def midpoint(signal, T):
    # A separate discrete passive system. One sample per flight.
    dt, keep, T = float(DELAY), float(KEEP), float(T)
    c, d, u = 11/(5*sqrt(5)), 2/(5*sqrt(5)), 1/sqrt(5)
    h = r = 0j
    denom = 1+dt*(.5/T-1j*OMEGA)/2
    field, removed, arrived = [], 0., 0.
    for p in signal:
        x = d*p+c*keep*r
        unused = -c*p+d*keep*r
        middle = (h+.5*dt*u*x/T)/denom
        h = 2*middle-h
        y = d*x+.8*middle
        dump = abs(unused)**2+(1-keep**2)*abs(r)**2
        r = c*x-.6*middle
        field.append(y)
        arrived += abs(p)**2
        removed += abs(y)**2+dump
    final = abs(r)**2 + (T/dt)*abs(h)**2
    residual = abs(arrived-removed-final)/arrived
    return field, residual


def sample():
    rng = Random(332)
    source = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(32768)]
    first, r1 = midpoint(source, A)
    second, r2 = midpoint(source, B)
    ab, r3 = midpoint(first, B)
    ba, r4 = midpoint(second, A)
    residual = max(r1, r2, r3, r4)
    mismatch = max(abs(x-y) for x, y in zip(ab, ba))
    assert max(abs(x-y) for x, y in zip(first, second)) > 1e-6
    assert residual < 1e-11 and mismatch < 1e-11
    print('Midpoint sample max complex difference', mismatch,
          'maximum relative energy residual', residual)


if __name__ == '__main__':
    verify_thermal()
    verify_band()
    verify_flat()
    sample()
