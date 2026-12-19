"""Interval checks of radial feedback deadlines and comoving yield fractions.

Run with Python 3.12+, standard library, assertions enabled. Reuses the
outward-rounded interval arithmetic in the three earlier timing studies.
"""
from fractions import Fraction as Q
from pathlib import Path
from hashlib import sha256
from runpy import run_path

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

path = Path(__file__).resolve().parents[1]/"HDBLAST_CAUSAL_REPLY_20261218"/"bounds.py"
assert sha256(path.read_bytes()).hexdigest() == "600a4a772eab17cb1bbb55b238d9b8fd036e6f39570cdfc798723ab85438f009"
base = run_path(str(path))
I, Jet, num, first, point = [base[k] for k in ("I","Jet","num","first","point")]
zero, one, two, e, B = map(point, ("0", "1", "2", "1.8", "1.125"))
A = (one+e*e).root()
g = num(3)*A/e-e/A
sigma0 = (A-(A*A-num(8)/(e*e)).root())/(two*e)


def derivatives(state, order, wall):
    """Divided derivatives in background emitter proper time."""
    out = [Jet([v]) for v in state]
    for k in range(order):
        def const(c):
            return Jet([c]+[zero]*k)
        sigma = out[0]
        j = const(g)-const(num(8))*sigma
        b = const(A)-const(two*e)*sigma
        mass = const(e*e)*(const(A*A)-b*b)
        rhs = [const(zero)-sigma*j]
        if wall:
            z, Y = out[1:3]
            zz = z*z
            tension = const(B)+Y*zz*zz
            H = (tension*tension-const(one)-zz+mass*zz*zz).root()
            x = tension+H
            rhs.extend([const(zero)-x*H/b, const(two*e*e*e)*b*sigma*j/x])
            if len(state) == 4:
                rhs.append(x/(z*b))
        else:
            y = out[1]
            yy = y*y
            rhs.append((const(one)+yy-mass*yy*yy)/(const(two)*b))
        for value, rate in zip(out, rhs, strict=True):
            value.a.append(rate.a[k]/num(k+1))
    return out


def advance(state, duration, wall=False):
    """Degree-nine local series plus a tenth-degree interval remainder."""
    speeds = (1, 2, 6, 7)[:len(state)] if wall else (1, 1)
    scale = one.hi
    n = (duration.hi*100 + scale-1)//scale
    h = duration/num(n)
    assert h.lo > 0
    for _ in range(n):
        box = [v+I(-k*h.hi, k*h.hi) for v,k in zip(state, speeds, strict=True)]
        high = derivatives(box, 10, wall)
        for y,k in zip(high, speeds, strict=True):
            assert y.a[1].inside(-k, k)
        low = derivatives(state, 9, wall)
        state = []
        for row, tube in zip(low, high, strict=True):
            y = tube.a[10]
            for z in reversed(row.a):
                y = z+h*y
            state.append(y)
    return state


def bound(name, value, lo, hi):
    print(name, value.show(), flush=True)
    assert value.inside(Q(lo), Q(hi))


def verify():
    # Uniform radius ceiling for the entire earlier comparison class.
    product = Q('.463')*Q('1.588')
    ceiling = Q('1.8')*(1+(1+Q('1.8')**-2)/(2*product))
    assert ceiling < Q('3.40189') < Q('7.47206705')

    t, state = zero, [sigma0, first("1.8"), zero, zero]
    records = {}
    for label in ('.0494316890', '.0494316892', '.0985776947', '.0985776949',
                  '.5049094069', '.5049094071', '.65', '.7891000300', '.7891000303'):
        end = point(label)
        if label == '.5049094069':
            state = state[:3]  # Proper time diverges at z=0.
        state = advance(state, end-t, wall=True)
        records[label] = state
        print('Wall', label, *(v.show() for v in state), flush=True)
        t = end
    assert records['.7891000300'][1].lo > 0 > records['.7891000303'][1].hi
    assert records['.5049094069'][1].hi < (one/point('7.47')).lo
    bound('Radius at .65', one/records['.65'][1], '15.4526242', '15.4526243')

    # A positive ray residual means it has already crossed the emitter.
    def check(d, event, sign):
        sigma, z = (sigma0, first("1.8")) if d == '0' else records[d][:2]
        _, y = advance([sigma,z], point(event)-point(d))
        error = y-one/e
        print("Ray", d, event, error.show(), flush=True)
        assert error.lo > 0 if sign > 0 else error.hi < 0

    check('0', '.5049094069', -1)
    check('0', '.5049094071', 1)
    check('.0494316890', '.65', 1)
    check('.0494316892', '.65', -1)
    check('.0985776947', '.7891000300', 1)
    check('.0985776949', '.7891000303', -1)

    # The receiver's radius, proper age and comoving yield increase.
    def hull(lo, hi, i):
        return I(records[lo][i].lo, records[hi][i].hi)

    early, late = '.0985776947', '.0985776949'
    y_total = hull('.7891000300', '.7891000303', 2)
    bound("Radius at last useful departure", one/hull(late, early, 1),
          '2.92470936', '2.92470937')
    bound("Proper age at last useful departure", hull(early, late, 3),
          '.32153261', '.32153262')
    bound("Fraction acquired by last useful departure", hull(early,late,2)/y_total,
          '.11405871', '.11405872')
    answer = hull('.5049094069', '.5049094071', 2)
    bound("Fraction acquired by first possible answer", answer/y_total,
          '.66488137', '.66488138')


if __name__ == '__main__':
    verify()
