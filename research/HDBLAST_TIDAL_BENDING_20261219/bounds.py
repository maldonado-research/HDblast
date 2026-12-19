"""Directed interval checks for response.md and quiet.md, Python 3.12+."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Enable assertions")
source = Path(__file__).resolve().parents[1]/'HDBLAST_CAUSAL_REPLY_20261218'/'bounds.py'
assert sha256(source.read_bytes()).hexdigest() == '600a4a772eab17cb1bbb55b238d9b8fd036e6f39570cdfc798723ab85438f009'
prev = run_path(str(source))
I, num, p, solve = (prev[k] for k in ('I', 'num', 'point', 'solve'))
zero, one, two, three, four, eight = map(num, (0, 1, 2, 3, 4, 8))
e = num(9, 5)
A = (one+e*e).root()
a, c, d = e/A, A/e, one/(A*e)
g = three*c-a
L, D = eight/(e*e), num(5)/(e*e)
W = three/(e*e)+one/(A*A)
s2, B = L-W, (three*c+a)*D
s = s2.root()
sigma0 = (A-(A*A-eight/(e*e)).root())/(two*e)
j0 = g-eight*sigma0


def check(name, val, lo, hi):
    assert val.inside(Q(lo), Q(hi)), (name,val.show())
    print(name, val.show(14))


def exp(x):
    """For 0 <= x <= 3 the tail after degree 44 is below twice the next term."""
    assert x.lo >= 0 and x.hi <= num(3).hi
    t = total = one
    for i in range(1,45):
        t = t*x/num(i)
        total = total+t
    return I(total.lo,(total+two*t*x/num(45)).hi)


def margins():
    assert (W-d*(three*c+a)).lo <= 0 <= (W-d*(three*c+a)).hi
    assert j0.lo>0 and (g-j0).lo>0
    assert (g-j0/two).hi<p('2.1').lo and g.lo>num(2).hi
    assert B.hi<p('6.65').lo and c.hi<p('1.145').lo and L.hi<p('2.47').lo
    t, b = p('.8'),p('2.1')
    v = exp(s*t)
    assert ((v-one/v)/(two*s*t)).hi<p('1.15').lo
    check('Impulse lower ratio',one-L*(exp(b*t)-one-b*t-b*b*t*t/two)/(b*b*b*t),'.57','.58')
    cap = B*p('1.15')*t*t/two+three*c+L/two*(exp(b*t)-one)/b
    check('Impulse feedback bound',cap,'8','8.5')
    assert (one/(one-p('8.5')*t*t/num(24))).hi < p('1.3').lo
    assert Q('1.3')*Q('1.15')*Q('.8')**2/24 < Q('.04')
    assert (two*d/D).lo>p('.34').hi and (exp(s*t)+one/exp(s*t)).hi<num(4).lo
    # Core causal diamond. At z=arctan(e)-.192, sin z=(e cos .192-sin .192)/A.
    assert (p('.79')/A).hi<p('.384').lo
    h = A*(c/two+d)
    u = p('.192')
    cos_lower = one-u*u/two
    sin_upper = u-u*u*u/num(6)+u*u*u*u*u/num(120)
    sin_lower = (e*cos_lower-sin_upper)/A
    assert sin_lower.lo>0 and (num(35,4)/(sin_lower*sin_lower)).hi < num(15).lo
    assert (num(35,4)-A*A/four).lo>0
    t = two*u
    check('Robin contraction',num(15)*t*t/four*(two*exp(h*t)+one)/three,'.89','.91')
    assert (D*p('.04')*p('.79')/two).hi<p('.025').lo


def time(terminal,lo,hi):
    """Convert the mass at the last useful ray to proper time by logistic decay."""
    m = solve("1.8",terminal=terminal,steps=128)[0]
    sigma = (A-(A*A-m/(e*e)).root())/(two*e)
    j = g-eight*sigma
    ratio = (j*sigma0)/(sigma*j0)
    assert exp(g*p(lo)).hi < ratio.lo < ratio.hi < exp(g*p(hi)).lo
    print('Source time between',lo,hi)
    return I(p(lo).lo,p(hi).hi)


def coefficients(y,order):
    # X, X', y=-n, theta=y', q, j. Instantaneous R=y/4.
    out = [y]
    for i in range(order):
        X,U,Y,H,Q0,J = out[i]
        jq = sum((out[m][5]*out[i-m][4] for m in range(i+1)),zero)
        jj = sum((out[m][5]*out[i-m][5] for m in range(i+1)),zero)
        f = (U, s2*X+Y/four, H, L*Q0/two+B*X+three*c*Y/four,
             g*Q0-jq/two-two*H+Y/four, g*J-jj)
        out.append(tuple(v/num(i+1) for v in f))
    return out


def instant(t):
    y = (one,zero,zero,zero,zero,j0)
    steps = 96
    h = t/num(steps)
    speed = (4,5,14,40,60,6)
    for _ in range(steps):
        box = tuple(v+I(-k*h.hi,k*h.hi) for v,k in zip(y,speed,strict=True))
        tube = coefficients(box,12)
        for k,v in zip(speed,tube[1],strict=True):
            assert v.inside(-k,k)
        z = tube[-1]
        for row in reversed(coefficients(y,11)):
            z = tuple(v+h*q for v,q in zip(row,z,strict=True))
        y = z
    return y[0]


def check_end(t,limits):
    v = exp(s*t)
    base = (v+one/v)/two
    norm = ((v*v-one/(v*v))/(eight*s)-t/two)/s2
    quiet = D*(base-one)/norm.root()
    general = quiet/(L+d*d).root()
    for label,val,pair in zip(('No response','Instantaneous','Tidal norm','Robin norm'),
                              (base,instant(t),general,quiet),limits,strict=True):
        check(label,val,*pair)


if __name__ == '__main__':
    margins()
    check_end(time(6,'.4369694349868','.4369694349871'),
              [('1.12743340810','1.12743340812'),('1.12996843','1.12996845'),
               ('.72141056635','.72141056638'),('1.15017568739','1.15017568743')])
    check_end(time(0,'.7891000301490','.7891000301493'),
              [('1.43540588583','1.43540588587'),('1.46251262','1.46251267'),
               ('.96026700001','.96026700005'),('1.53099470445','1.53099470449')])
    print('All bounds passed.')
