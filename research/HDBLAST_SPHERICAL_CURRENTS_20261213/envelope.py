"""Bound changes of cumulative long-wave work for every cold birth on fixed histories."""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
A, B, H = 1.415, 3.317, 4.72e-10
UP, DOWN = 1+2**-20, 1-2**-20


def require(ok, item):
    if not ok:
        raise ArithmeticError(item)


def constants():
    F = Fraction
    require(F('1.415')**2 > 2 and F('3.316')**2 < 11 < F('3.317')**2, 'profiles')
    require(F('4.72e-10')*F('4.69')*452540941 > 1, 'angular rate')
    require(F('.999')*F('1.002') > 1 and F('.286')*F('.999') > F('.285'), 'scale')
    require(F('3.14')*F('.285')**2 > F('.255'), 'activation')
    require(F('.303')**2 < F('.00149')*2*F('3.14')**3, 'birth coefficient')
    require(np.finfo(np.float64).eps == 2**-52, 'binary64')


def weight(field, tau):
    # exp(-x) <= (1+x/2^14)^(-2^14). Cap the exponent from above at weak fields.
    v = 1/(1+np.minimum(.255/np.maximum(field, 1e-16), 90.)/16384)
    for _ in range(14):
        v *= v
    return UP*.00149*tau*field*field*v


def profiles(same):
    # Dyadic radial intervals in t=|z_k|². The relative angle is integrated analytically.
    ticks = list(range(0, 768, 32))+list(range(768, 992, 8))+list(range(992, 1024, 2))+[1023, 1024]
    t = np.array(ticks)/1024.
    t5 = t*t*t*t*t
    f = np.array([isqrt((i if same else 1024-i)*2**39) for i in ticks])*2.**-24
    lo = np.minimum(f[:-1], f[1:])
    hi = np.maximum(f[:-1], f[1:])+2.**-24
    return lo, hi, 3.316*t5[:-1], 3.317*t5[1:], np.diff(t)


def history(pulse, same, end):
    key = ('mainsame' if same else 'mainapart')+str(pulse)
    with np.load(ROOT/'paths.npz') as table:
        v = dict(zip(table['labels'], table[key].T))
    s = v['s']
    j = np.searchsorted(s, end)
    require(s[0] == 0 and s[j] == end and j <= 3200 and np.all(np.diff(s) > 0), 'knots')
    require(v['alpha'].min() > .9991 and v['alpha'].max() <= 1, 'scale')
    def absolute(k):
        return np.maximum(abs(v[k][:j]), abs(v[k][1:j+1]))
    def endpoints(k):
        x, y = v[k][:j], v[k][1:j+1]
        return np.array([np.minimum(x, y), np.maximum(x, y)])
    y3, y12, x3, x12 = map(absolute, ('y3', 'y12', 'x3', 'x12'))
    return s[:j+1], y3, y12, x3, x12, endpoints('y3'), endpoints('y12')


def work(pulse, same, end):
    s, y3, y12, x3, x12, b3, b12 = history(pulse, same, end)
    cut = np.searchsorted(s, 400000.)
    step = np.diff(s)
    tau = step*1.002
    early = weight(A*y3+B*y12, tau)[:cut].sum()*2*A*(y3*tau).sum()
    step, tau, y3, y12, x3, x12 = [v[cut:] for v in (step, tau, y3, y12, x3, x12)]
    u, U, v, V, width = profiles(same)
    field = y3[:, None]*U+y12[:, None]*V
    members = weight(field, tau[:, None])*width
    Ly = A*y3+33.18*y12
    Hy = 299*y12
    Ax = A*x3+B*x12
    Lx = A*x3+33.18*x12

    def row(v):
        return v[:, None]

    def impulse(i, ends):
        # Enclose the absolute signed time integral from any birth in bin i
        # to any subsequent point in each observation bin.
        left, right = ends[:, cut+i:]
        def cover(x):
            return UP*np.cumsum(np.maximum(x, 0)*tau[i:])
        def within(x):
            out = np.zeros(len(left))
            out[2:] = DOWN*np.cumsum(np.maximum(x[1:-1], 0)*step[i+1:-1])
            return out
        p, q = cover(right), cover(-left)
        a, b = within(left), within(-right)
        return DOWN*np.maximum(0., np.maximum(a-q, b-p)), np.maximum(p, q)

    out = np.zeros_like(members)
    for i in range(len(y3)):
        r = slice(i, None)
        delta = H*np.cumsum(tau[r])
        D = np.cumsum((Ly[r]*delta+Ax[r])*tau[r])
        a, b = impulse(i, b3)
        c, d = impulse(i, b12)
        l3, l12 = DOWN*row(a)*u, DOWN*row(c)*v
        mom = DOWN*np.maximum(l3-UP*row(d)*V, l12-UP*row(b)*U)
        # 1/w bounds the angular RMS reciprocal energy of a stationary pair.
        w = DOWN*np.sqrt(np.sqrt((.285**2+np.maximum(mom, 0.)**2)*(.285**2+(l3+l12)**2)))
        q = row(D)/w
        dv = np.minimum(q*2, 2.)
        dg = H*np.cumsum(row(tau[r])*(row(delta)+dv), axis=0)
        dp = np.cumsum(row(tau[r])*(row(Ly[r])*dg +
                       row(Hy[r]*delta*delta/2+Lx[r]*delta)+row(Ax[r])*dv), axis=0)
        avg = np.minimum(2., dp/w+2*q*q)
        z = A*np.minimum(2., avg+dg+row(delta)*dv)
        out[i, :] = members[i, :]*np.sum(z*row(y3[r]*tau[r]), axis=0)
    bound = UP*(early+out.sum())
    print(pulse, 'same' if same else 'apart', end, 'upper bound', bound, flush=True)
    return bound


if __name__ == '__main__':
    constants()
    with np.errstate(all='raise'):
        for pulse in [0, 1]:
            require(work(pulse, True, (705360, 745008)[pulse]) <
                    (5.2e-9, 3.9e-8)[pulse]*DOWN, 'coincident')
            require(work(pulse, False, 745008) <
                    (2e-4, 5.2e-5)[pulse]*DOWN, 'disjoint')
