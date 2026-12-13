"""Additional rational checks for amplification in the full positive curl band."""
from fractions import Fraction as F
from pathlib import Path
import runpy

if not __debug__:
    raise SystemExit('Keep assertions enabled.')


first = Path(__file__).resolve().parent.parent/'HDBLAST_FIRST_PULSE_20261213'
window = runpy.run_path(str(first/'window.py'))
onset = window['onset']
low = runpy.run_path(str(first/'low.py'))
T, early, start, point = 550000, 20000, 198000, 15
c, V, m = F('5.65e-9'), F('1.9e-11'), F('.28')
eps, W = F('1e-21'), F('1e-7')
seed, x0, D0 = F('3.17e-18'), F('3.85e-18'), F('.96')
S, h = onset['S'], onset['h0']
assert sum(n*n-1 for n in range(3,13)) == 635 < 3*point**2


def early_scalar(case):
    """Extend history.py's terminal integral check to every initial prefix."""
    D, lo, hi = onset['D'], onset['lo'], onset['hi']
    bracket, intersect, advance, acceleration = (
        onset[name] for name in ('bracket', 'intersect', 'advance', 'acceleration'))
    B = F(case['B'])
    t = j = phi = u = (0, 0)
    terminal = []
    for tn, jn in case['incident'][1:]:
        tt, jj = bracket(tn), bracket(jn)
        step = tt[0]-t[1], tt[1]-t[0]
        assert step[0] > 0
        inlet = min(j[0], jj[0]), max(j[1], jj[1])
        span = 0, step[1]
        speeds = -168*D//1000, 168*D//1000
        phis = intersect((-D//2500,D//2500), advance(phi,span,speeds))
        for _ in range(4):
            slopes = acceleration(speeds, phis, inlet)
            speeds = intersect(speeds, advance(u,span,slopes))
            phis = intersect(phis, advance(phi,span,speeds))
        assert max(map(abs,speeds)) < D*F('.0095')
        assert min(speeds[0],0)*B/(lo*D) > F('-3e-8')
        assert phis[1]*B/D < 850
        if tt[1]*hi >= F('.9999')*early*D:
            terminal.append(B*phis[0]/D)
        if tt[0]*lo > early*D:
            break
        phi = intersect(phis,advance(phi,step,speeds))
        u = intersect(speeds,advance(u,step,slopes))
        t, j = tt, jj
    else:
        raise ArithmeticError('incident coverage')
    assert min(terminal) > 500 and 850+2*early*F('3e-8') < 851


def prefix():
    y, d = F('1.08'), F('.744')
    assert T == onset['T'] and early == onset['t0']
    assert 4*10**6-1 >= 3*10**6
    assert early*x0*c < F('4.36e-22') and c/F('.069') < F('1e-7')
    assert point*T*y*(W+eps) < 1
    drift = early*c*y*(851*x0+eps)
    assert drift < F('4e-19') < c*early**2*F('6e-19')/2
    assert seed+drift < F('3.57e-18') < x0
    assert y*(851*F('3.57e-18')+eps) < F('3.3e-15')
    assert F('3.889e-8') > 11*10**6*F('3.3e-15')
    xmax = seed + c*T*y*(W+eps)
    assert (F('1.05')*(W+eps)+F('1.415')*F('.35')*F('1e-11')+xmax)**2 < 2*F('5.6e-15')
    # The angular tangent bound remains valid since C^2 <= 5C-4I.
    for n in range(3,13):
        z = F(n,3)
        assert z*z <= 5*z-4
    rate = F('1.67e-5')
    assert F('.75')*onset['a']*onset['c0'] > (rate*onset['M'])**2
    i2 = start*F('1e-9') + W/(2*rate) + 2*T*eps
    assert i2 < F('.0032')
    assert point*y*(start*F('1e-9')+W/rate+T*eps) < F('.101')
    # Relative-energy current identity with the all-mode pointwise factor.
    sw, dsw = F('1.5e-12'), F('4.6e-9')
    endpoint = F('.286')*d
    diag = point*d*d*i2/(2*m) + 2*point*d*sw*T
    transport = F('.141')*d*(point*y*i2+V*T)
    derivative = F('.286')*dsw*y*T
    background = F('1e-20')*y*T*T
    total = endpoint+diag+transport+derivative+background
    assert total < F('.267')
    print('Bound on integrated raw current divided by shifted drive, rounded', float(total))


def excitation():
    # The original test fits because |F| < .101 < .22. Only the derivative changes.
    e = F('.0017')
    assert (1000+2/m)*(point*F('1.1e-7')+V) < e
    for d,bl,bh,coef in [(2,'.002863','.002934','.000594'),
                         (1,'.05057','.05065','.01207'),
                         (1,'.06055','.06064','.01448')]:
        A2 = 20-F(4*d,3)
        denominator = F(bh)*A2 + F('.005')*(F(2,d)+2*e+A2*e**2)
        assert (F(bl)*(20-d)/2)**2 > 20*denominator*F(coef)
    # Upper bound on absolute modified density divided by scalar kinetic at tau.
    kin = (F(452540941)/5201360000)**2/2
    assert (F('2.001e-25')*F('5.6e-15')/F('.9999')**4 + F('2.2e-48'))/kin < F('3e-37')


def extension():
    p = F('5.5e-15')
    assert x0**2/(2*F('1.4e-9'))+F('.54')*((W+eps)**2+(F('1e-9')+eps)**2/F('.069')) < p
    assert F('.000218')**2 > 8*c/D0
    assert 547000+280000 < F('.002')*452540941
    for duration, upper, fraction in [(200000,'1e5','2.88e-18'),
                                      (207000,'4.6e5','1.33e-17'),
                                      (280000,'4e12','1.16e-10')]:
        exp_upper = low['exp_box'](duration*F('.000218'))[1]
        assert 2*p*exp_upper < F(upper) < F('4.5e12')
        density = F('2.001e-25')*F(upper)/F('.9999')**4 + F('2.2e-48')
        assert density*2/F('.118')**2 < F(fraction)
        print('Additional time', duration, 'positive energy cap', upper, 'late ratio below', fraction)


if __name__ == '__main__':
    onset['margins']()
    window['margins']()
    for name, case in onset['data']['inputs'].items():
        early_scalar(case)
        lower, upper, hd = onset['bins'](case)
        onset['mass_moments'](hd)
        assert min(lower[(start-early)//h:]) > S
        earliest = window['earliest'](upper)
        latest = onset['grow'](lower,False)
        assert all(t >= a for t,a in zip(earliest,(start,224000,249000)))
        assert all(t <= b for t,b in zip(latest,(412000,479000,547000)))
        if name.endswith('-16384'):
            assert latest[-1] <= 533000
        print(name, 'first crossings later than', earliest, 'and by', latest)
    prefix()
    excitation()
    extension()
