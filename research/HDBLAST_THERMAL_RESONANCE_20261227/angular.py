"""Exact checks of the directional energy test for parallel resonators.

Run with Python 3.12 and assertions enabled. No data files are required.
The initial pressure bound and launch law are inputs from earlier studies.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Enable assertions")


def exponential_lower(z, n=24):
    return sum(z**i / factorial(i) for i in range(n + 1))


tau = F('.00016')
start = F('.10001')
finish = F('.10401')
ramp_end = F('.10')
window = F('.0005')
elapsed = finish - ramp_end
span = finish - start
draw_time = span - window
assert start - F('.00001') == ramp_end
assert window < draw_time
assert exponential_lower(2 * window / tau) > 500

# The full launch satisfies 0 < f'/f < 3.84, 0 < j'/j < .70,
# and -C'/C = 2.5 (g - 8 Sigma) < 6.4.
assert 1 - F('3.84') * elapsed > F('.984')
assert 1 - F('6.4') * elapsed > F('.974')
assert F('.0002435') / (1 - F('.70') * (start - ramp_end)) < F('.000244')
assert span / (1 - F('.70') * elapsed) < F('.004012')

# G(1/4), G'(1/4), G'(1/2), using rational brackets on cube roots.
lo, hi = F('.629'), F('.630')
v = F('.908')
assert lo**3 < F(1, 4) < hi**3 and v**3 < F(3, 4)
assert F(1, 4) + (hi + 1 - v) / 8 < F('.341')
assert F('.35') * F('.984') > F('.341')
assert F('.90') < F('1.25') - F('.341')
slope = 1 + (1 / lo**2 + 1 / v**2) / 24
assert slope < F('1.156')
assert 1 / (F('1.156') * F('1.01')) > F('.856')
assert (12 * F('.1322'))**3 < 4
assert 1 / (F('1.1322') * F('1.01')) < F('.875')

# Power from all angular harmonics, including the discarded frequencies.
# I_k = k! zeta(k+1). Bound the tail by the integral starting at nine.
h = F(1, 2000)
powers = {1: 2, 2: 3, 3: 8, 4: F('25.125')}
for k, upper in powers.items():
    total = factorial(k) * sum(F(1, n**(k + 1)) for n in range(1, 10))
    assert total + F(factorial(k), k * 9**k) < upper
assert total > F('24.88')
assert F('1.8')**3 * (F('.68') * 10**6)**3 * F('1e-8') > 2000**3
all_modes = sum(coeff * h**(4 - k) * (powers[k] + h * factorial(k))
                for k, coeff in [(4, 1), (3, 4), (2, 6), (1, 5)])
port = F('1.013')
assert all_modes < F('25.2') < F('24.88') * port

# Width times maximum continuum power divided by reference luminosity.
width = (F('.90') - F('.35')) * F('1.01')
mixed_hot = port * F('1.25') * F('1.01') / F('.984')
mixed_out = 1 - width * (F('.875') - F('.856') * F('.974'))
assert width == F('.5555')
assert mixed_hot < F('1.30') and mixed_out > F('.977')
print("Disjoint samples, X cap and Y floor in reference power units",
      float(mixed_hot), float(mixed_out))


def test(z, p, gain, storage, draw_floor, allowed_ceiling, excess_floor):
    """z is the largest allowed squared coefficient of a direct row."""
    b2 = F(4, 5)
    assert z < p < 1
    k = b2 * (1 - z) * p / (p - z)
    remainder = k - p * b2
    assert remainder > 0
    assert gain == p + b2 * remainder
    assert storage == p + 2 * remainder
    assert 0 < gain < storage
    need = (F('.856') - gain * port) * F('.974') * width * draw_time / storage

    # Equal net outputs, distinct energy lifetimes, common integrating factor.
    eff = F(0)
    for w in (1, 2):
        pw = z + b2 * (1 - z) / (2 * w + b2)
        assert z < pw < 1
        assert b2 * (1 - z) / (pw - z) - b2 == 2 * w
        eff += 1 / (2 * pw)
    retained = F('.998') * (eff * F('.977') - F('1.30')) / 2
    available = F('.000244') - tau * retained
    assert need > F(draw_floor)
    assert 0 < available < F(allowed_ceiling)
    assert need - available > F(excess_floor)
    print("Direct input coefficient squared through", float(z))
    print("Required draw, available draw, minimum excess per reference power",
          float(need), float(available), float(need - available))
    return need - available


gap = test(F('.032'), F(4, 15), F(4, 5), F(8, 5),
           '.000053', '.000020', '.000034')
assert F('.000034') / F('.004012') > F('.0084')
test(F('.040'), F('.30'), F(531, 650), F(207, 130),
     '.000033', '.000029', '.000005')

# One number-conserving frequency conversion at fixed harmonic degree.
# q_in / q_out = (omega_out / omega_in)^3. Input is drawn only from E.
ratio = F('1.004')
offset = F('.0002')  # ell/f_* less than this from f_* > .00005
a, b = F('.35') + offset, F('.90') + offset
expand_a = b*(ratio**3-1)+a*(1-ratio**(-3))
expand_d = a*(ratio**3-1)+b*(1-ratio**(-3))
y = port*F('1.01')
add_a = y*((ratio-1)*F('.55')+ratio*expand_a)
add_d = y*((ratio-1)*(F('1.25')/F('.984')-F('.55'))+ratio*expand_d)
benefit = draw_time*add_a/2 + tau*(add_a+add_d)/2
assert benefit < F('.000034') < gap
print('Maximum repair for frequency ratio at most 1.004',float(benefit))
