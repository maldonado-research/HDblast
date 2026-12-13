"""Rational comparison for the impulse after the drive threshold."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit('Keep assertions enabled.')


def time_lower(r, b, n=4096):
    # Floor the inverse speed at each right endpoint to 8 decimal places.
    h = (1-r)/n
    total = 0
    for i in range(1,n+1):
        u = r+i*h
        square = F('.96')/(F('5.65e-9')*(F('1.87')*u*u+b))
        total += isqrt((10**16*square)//1)
    return h*total/10**8


if __name__ == '__main__':
    runpy.run_path(str(Path(__file__).with_name('masswork.py')))['knots'](extended=True)
    p = F('4.67e-16')
    assert F('4.5e-15')*851*F('3.85e-18')+F('1.87')*p < F('8.74e-16')
    assert F('3.85e-18')**2/(2*F('1.4e-9')) < p
    assert F('2.16e-8')**2 < p and p > F('2.4e-16')
    assert F('2e-28')/p + F('1.4e-11')*F('1.415')/F('2.16e-8') + 2*F('1.9e-6') < F('.00093')
    assert F('.01265')+F('.00093') < F('.0136')
    assert F('.0016')+F('.00093') < F('.0026')
    assert 547000+30000<=577000 and 533000+37000<=577000
    assert F('.002')*452540941>577000
    z = F('.000003')
    assert F('4e-27')/p < z*z
    for size, duration, floor, fine in [
            ('.501',6000,'.25',False),
            ('.301',11000,'.15',False),
            ('.101',20000,'.05',False),
            ('.011',28000,'.005',False),
            ('.00001',30000,'0',False),
            ('.00001',37000,'0',True)]:
        r = F(size)
        lower = time_lower(r,F('.0026' if fine else '.0136'))
        assert lower > duration and (r-z)/(2*(1+z)) > F(floor)
        print('Finer grids only' if fine else 'All inputs', 'r above', size,
              'through', duration, 'lower travel time rounded down', int(lower))
