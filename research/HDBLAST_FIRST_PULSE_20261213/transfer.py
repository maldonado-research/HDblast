"""Combine independent inequalities from relative, low, onset, window and masswork."""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Keep assertions enabled.")
w = F('1e-7')
eps = F('1e-21')
x = F('1.52e-10')
s = F('5.6e-15')
# sqrt(2 Q+) <= L + sqrt(2) ||sqrt(omega) S|| + |x|.
assert (F('1.05')*(w+eps)+F('1.415')*F('.35')*F('1e-11')+x)**2 < 2*s
assert F('7.49e-8')**2 > s
upper = F('1.4e-11')*F('7.49e-8')+F('1.9e-6')*s + F('1e-28')
assert upper < F('1.07e-18')
for e, band, raw, ratio in [('3.25e-8','6.27e-19','1.16e-17','.0021'),
                            ('3.8e-8','8.57e-19','1.63e-17','.003')]:
    assert F('.000594')*F(e)**2 > F(band)
    assert F('.01207')*F(e)**2 - upper > F(raw)
    assert F(raw)/F('5.401e-15') > F(ratio)
assert 600==30*20 and 450000-316000==134000
kin = (F(452540941)/5201360000)**2/2
assert kin > F('.00378')
assert F('2.001e-25')*s/F('.9999')**4 < F('1.13e-39')
assert F('1.13e-39')/kin < F('3e-37')
assert F('9.22e-20')*2/F('.118')**2 < F('1.33e-17')
assert F('8.62e-23')*2/F('.118')**2 < F('1.24e-20')
# A fresh local constant-field formula evaluated on the same small field.
peak = F('4e-7')
assert F('3.61')*F('1.1e-7') < peak
assert F('3.141')*F('.28')**2/peak > 260000*F('2.31')
assert F('2.718')**2*sum(F('.31')**i/d for i,d in enumerate([1,1,2,6,24]))>10
assert 550000*peak**2 < 1
print('Verified raw electric work, low momentum floors, shell fractions and local-rate diagnostic.')
