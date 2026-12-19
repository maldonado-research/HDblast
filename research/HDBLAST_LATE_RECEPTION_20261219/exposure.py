"""Finite receiver exposure in the pressure-adjustable spherical family.

Python 3.12, standard library. The control rate refers to wall proper age.
Search bounds hold for exact evolutions. RK4 and the reported extrema are numerical.
"""
from functools import lru_cache
from heapq import heappush, heappop
from math import ceil, sqrt
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Enable assertions")

model = runpy.run_path(str(Path(__file__).with_name('radial.py')))
B, e, A, C = (model[k] for k in ('B', 'e', 'A', 'C'))
star = .50490940702548449
opening = 3.671418026706
closing = opening + 1
K = 2.


def integrate(state, duration, left, right, n):
    """Single linear segment with prescribed one-sided endpoint fractions."""
    if duration <= 0:
        return state
    count = ceil(duration*n)
    dt = duration/count

    def slope(vals, fraction):
        mu, z, Y = vals[:3]
        b = sqrt(A*A-mu/e**2)
        L = 2*e*b*b*(A-b)*(4*b-C)
        H = sqrt((B+Y*z**4)**2-1-z*z+mu*z**4)
        x = B+Y*z**4+H
        loss = fraction*L*z/x
        gain = loss/(2*x)
        return -loss, -z*H, gain, gain*z**4, z*gain, H*z*Y

    for i in range(count):
        def add(k, t):
            return tuple(y+t*dt*v for y,v in zip(state,k,strict=True))
        mid = left+(right-left)*((i+.5)/count)
        a = slope(state,left+(right-left)*(i/count))
        b = slope(add(a,.5),mid)
        c = slope(add(b,.5),mid)
        d = slope(add(c,1),left+(right-left)*((i+1)/count))
        state = add(tuple(w+2*x+2*y+z for w,x,y,z in zip(a,b,c,d,strict=True)),1/6)
    return state


def experiment(n):
    early = model['evolve'](0.,star,model['initial'],0.,4096)
    start = early[:3]+(0.,0.,0.)
    length = opening-early[3]
    assert length > 2/K  # example has a zero plateau for every c
    assert closing-opening >= 1/K

    @lru_cache(maxsize=None)
    def before(c):
        if c is None:  # full history
            return integrate(start,length,1,1,n)
        if c == -1:  # freely switched off
            return integrate(start,length,0,0,n)
        assert 0 <= c <= 1
        d = integrate(start,1/K,1,0,n)
        d = integrate(d,length-(1+c)/K,0,0,n)
        return integrate(d,c/K,0,c,n)

    @lru_cache(maxsize=None)
    def test(pre, post):
        assert 0 <= post <= 1
        initial = before(pre)[:3]+(0.,0.,0.)
        ramp = (1-post)/K
        row = integrate(initial,ramp,post,1,n)
        mu,z,Y,area,heat,work = integrate(row,closing-opening-ramp,1,1,n)
        assert abs(heat-work-(z*Y-initial[1]*initial[2])) < 1e-9
        return area/(closing-opening), Y*z**4, Y, heat, work

    return test


def search(test, tolerance=2e-7):
    """Split intervals by their upper estimate. No unimodality assumption."""
    normal = test(None,1)[0]
    def ratio(lo,hi):
        return test(lo,hi)[0]/normal
    queue = []
    def insert(lo,hi):
        heappush(queue,(-ratio(lo,hi),lo,hi))
    insert(0.,1.)
    best = max((ratio(c,c),c) for c in (0.,.5,1.))
    count = 0
    while -queue[0][0]-best[0] > tolerance:
        bound,lo,hi = heappop(queue)
        mid = (lo+hi)/2
        value = ratio(mid,mid)
        assert value <= -bound+1e-9
        best = max(best,(value,mid))
        insert(lo,mid)
        insert(mid,hi)
        count += 1
        assert count < 4000
    return best[1], best[0], -queue[0][0], count


def run(n):
    test = experiment(n)
    ref = test(None,1)
    result = search(test)
    c,lower,upper,count = result
    print('steps per unit',n,'best sampled c',c,'ratio',lower,'upper estimate',upper,'splits',count)
    print('case    mean flux    ratio    final density ratio    final yield ratio    heat    work')
    answer = []
    for label,pre,post in [('full',None,1),('free',-1,1),('zero',0,0),
                           ('half',.5,.5),('one',1,1),('best',c,c)]:
        m,rho,Y,heat,work = test(pre,post)
        vals = (m,m/ref[0],rho/ref[1],Y/ref[2],heat,work)
        print(label,*(f'{v:.12g}' for v in vals))
        answer.append(vals)
    assert 0 < c < 1 and answer[1][1] > upper >= lower > answer[4][1] > 1.
    assert min(v[1] for v in answer) > 0
    assert all(v[2]<1 and v[3]<1 for v in answer[1:])
    assert upper-lower <= 2e-7
    return answer


if __name__=='__main__':
    coarse,fine = run(64),run(128)
    drift = max(abs(a/b-1) for xs,ys in zip(coarse,fine,strict=True)
                for a,b in zip(xs,ys,strict=True))
    print('largest fractional step change',drift)
    assert drift < 1e-6
