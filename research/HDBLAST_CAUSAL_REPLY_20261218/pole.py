"""Numerical residue of the earliest reply radius at the lifetime threshold.

Run python3 -I -B pole.py with independent.py, Python 3.10+ and mpmath 1.3.0.
For a zero-stress test signal write T(e) = u_infinity - u_return.
Since dz/du = -H x, the inverse radius at immediate reply obeys
z_reply = (H x)_infinity T + O(T^2). At the crossing its derivative
is (H x)_infinity T'(e_c). This uses only the two physical event times.
The checks below are numerical and do not give interval enclosures.
"""
from pathlib import Path
from runpy import run_path

from mpmath import mp


model = run_path(str(Path(__file__).with_name('independent.py')))


def slope(e, order, h):
    """Fourth-order symmetric difference of the event-time difference."""
    def gap(t):
        return model['gap'](t, 'limit', order)  # -T
    return (gap(e+2*h)-gap(e-2*h)+8*(gap(e-h)-gap(e+h)))/(12*h)


def vacuum_slope(e, B):
    """Differentiate the two vacuum travel integrals at the first reception."""
    q = model['first'](e).z
    H = mp.sqrt(B*B-1-q*q+8*q**4)
    return (3+2*H*(B+H)/(1+q*q-8*q**4))/(1+e*e-8/e**2)


def reply(e, order):
    if order:
        return 1/model['events'](e, order, True)['return'].z
    q = model['first'](e).z
    travel = 2*model['stationary_time'](e, 1/q, 8)
    z = mp.findroot(lambda v: model['coast'](v, q)-travel, (0, q))
    return 1/z


def measure(name, order):
    B = mp.mpf(9)/8
    H = mp.sqrt(B**2-1)
    speed = H*(B+H)
    seeds = (mp.mpf('1.72'), mp.mpf('1.78'))
    ec = mp.findroot(lambda t: model['gap'](t, 'limit', order), seeds,
                     tol=mp.mpf('1e-35'))
    coarse = slope(ec, order, mp.mpf('1e-6'))
    fine = slope(ec, order, mp.mpf('1e-8'))
    if not (fine > 0 and abs(fine-coarse) < mp.mpf('1e-17')):
        raise ArithmeticError('Slope refinement')
    if order:
        D = model['events'](ec, order, True)['limit'].D
        mass = ec**2*(1+ec**2-D**2)
    else:
        mass = 8
        if abs(fine-vacuum_slope(ec, B)) > mp.mpf('1e-26'):
            raise ArithmeticError('Analytic vacuum slope')
    # At contact b_u=(1+b^2-mu b^4)/2. For M=b-1/e at fixed target z,
    # M_e=b_u T' and M_z=-b_u/(H x). The factor b_u cancels in the ratio.
    bu = (1+1/ec**2-mass/ec**4)/2
    Me, Mz = bu*fine, -bu/speed
    residue = -Mz/Me
    print(name, 'critical e', mp.nstr(ec, 25))
    print("T', M_e, M_z, residue", *(mp.nstr(v, 23) for v in (fine, Me, Mz, residue)))
    print('Slope change under refinement', mp.nstr(abs(fine-coarse), 6))
    print('e - critical e, actual reply radius, scaled radius, scaled error')
    previous = mp.inf
    for n in (3, 6, 9, 12):
        delta = mp.mpf(10)**(-n)
        radius = reply(ec+delta, order)
        error = abs(delta*radius-residue)
        if not (radius > 0 and error < previous and error < 10*delta):
            raise ArithmeticError('Reply radius scaling')
        print(*(mp.nstr(v, 17) for v in (delta, radius, delta*radius, error)))
        previous = error


if __name__ == '__main__':
    with mp.workdps(55):
        measure('vacuum', 0)
        measure('saturated', 60)
