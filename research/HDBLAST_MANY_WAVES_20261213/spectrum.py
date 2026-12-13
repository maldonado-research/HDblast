"""Exact rational comparison for the spectral and time limits in spectrum.md."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit("Keep assertions enabled.")

onset = runpy.run_path(str(Path(__file__).resolve().parent.parent /
                           "HDBLAST_FIRST_PULSE_20261213/onset.py"))
scale = 10**40
c = F('5.65e-9')/12
a = c/F('.979')
b = F('1.87')/F('.979')/F('.9999')
assert F('.979')**2 < F('.96')
eps = F(onset['data']['epsilon'])
mass = F('1.4e-11')
delta = F('.000098')
assert F('1.9e-6')+delta < F('.0001')
extra = F('2e-28') + mass**2/(4*delta)
assert eps/F('.9999')**4 < F('2.002e-25')
assert F('2.002e-25')*F('6.4e20') < F('.01')*F('.0130065')
assert F('2.002e-25')*F('8e19') < F('.00124')*F('.0130065')


def up(x):
    return F(-((-scale*x)//1),scale)


def sqrt_up(x):
    return F(1+isqrt((scale**2*x)//1),scale)


def step(x, y, first, second, h=1000):
    u, v = h*first, h*second
    z = u*v
    assert 0 < z < F('.012')
    d = 1+z/2+z*z/(24*(1-z/30))
    e = 1+z/6+z*z/(120*(1-z/42))
    return up(d*x+u*e*y), up(d*y+v*e*x)


# Maximum curl, early switch, last time with Q below 460000, 4.5e12 and 6.4e20.
limits = [
    (3,379,821,906,906), (4,346,728,861,906), (5,322,664,783,906),
    (6,305,616,725,851), (7,290,579,679,796), (8,279,548,642,752),
    (9,269,523,612,715), (10,260,501,585,683), (11,253,483,563,656),
    (12,246,466,543,632),
]
caps = {400:'.4',410:'3.2',420:'26',430:'210',440:'1710',450:'14000',
        460:'114000',465:'326000',470:'930000',480:'7600000'}
terminal = {3:'3.5e9',4:'1.1e15',5:'8e19'}


def run(upper, n, switch, first, second, third):
    x = F('3.85e-18')
    w = 851*x+F('1e-21')
    for value in upper[:switch-20]:
        x,w = step(x,w,F('1.08')*n*c,F(value,onset['S']))
    assert w < F('8e-8')
    y = sqrt_up(2*(extra+F('.54')*w*w)/F('.9999'))
    for t in range(switch+1,third+1):
        x,y = step(x,y,n*a,b)
        q = y*y/2
        if n == 12 and t in caps:
            assert q < F(caps[t]), (t,float(q))
        if t == first:
            assert q < 460000
        if t == second:
            assert q < F('4.5e12')
        if t == third:
            assert q < F('6.4e20')
        if t == 906:
            assert q < F(terminal[n])
    print(n, 'switch', switch, 'deadlines in thousands', first, second, third,
          'final comparison at last deadline (rounded)',float(q))


def mean_test():
    # Start the comparison at the actual first crossing. Check the
    # energy ceiling assuming the indicated mean index and duration.
    assert 2*(extra+F('.54')*F('1.00000000000001e-7')**2)/F('.9999') < F('1.05e-7')**2
    for n,t in enumerate([748,650,583,533,494,463,437,415,396,379],3):
        h = 2*sqrt_up(a*n*b)*t*1000
        # exp(h) <= (1-h/N)^(-N), rounding upwards at each squaring.
        N = 2**30
        z = up(1/(1-h/N))
        for _ in range(30):
            z = up(z*z)
        norm2 = b/(a*n)*F('7.91e-12')**2 + F('1.05e-7')**2
        assert norm2*z/2 < F('6.4e20')
        print('mean curl index at most', n, 'excludes one percent through',t*1000)


if __name__ == '__main__':
    cases = onset['data']['inputs']
    assert set(cases)=={f'{i}-{n}' for i in (0,1) for n in (8192,16384)}
    bounds = [onset['bins'](v)[1] for v in cases.values()]
    assert all(len(row)==530 for row in bounds)
    upper = list(map(max,zip(*bounds)))
    for row in limits:
        run(upper,*row)
    mean_test()
