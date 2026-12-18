"""Enclose moving-receiver and inward-light characteristics in five dimensions.

Python 3.12+, standard library. Run with assertions enabled. Uses the adjacent
launch and static studies for integer interval arithmetic and flight integrals.
"""
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError('Use Python with assertions enabled')
parent = Path(__file__).resolve().parents[1]
launch = parent/'HDBLAST_EMITTER_LAUNCH_20261218'/'bounds.py'
assert sha256(launch.read_bytes()).hexdigest() == 'd021ffc700a27bf8f07d94bbece1b992431adf94817d34e268dd3ea0f83d0d1a'
base = run_path(str(launch))
I, Jet, num, point, integrate, scale = (base[k] for k in ('I','Jet','num','point','integrate','scale'))
zero, one, two, four, eight, B = map(point, ('0','1','2','4','8','1.125'))

# Guesses only. Check both sides of each first-reception condition below.
seeds = {
    '1.8': '0.40539201703575862',
    '1.81750538160': '0.41463135442109789',
    '1.81750538161': '0.41463135442628821',
    '1.83621023268': '0.42418396358781503',
    '1.83621023269': '0.42418396359284364',
    '1.73908182773': '0.37007580545297564',
    '1.73908182774': '0.37007580545930268',
    '1.76526087168': '0.38596940091224693',
    '1.76526087169': '0.38596940091808597',
}


@lru_cache(None)
def first(e0):
    if e0 == "2":
        return num(1,2)
    e = point(e0)
    d = integrate(e, two, 'gap', 48, 11)
    z, eps = point(seeds[e0]), num(1, 10**16)
    lo, hi = z-eps, z+eps
    assert integrate(lo, num(1,2), 'free', 48, 11).lo > d.hi
    assert integrate(hi, num(1,2), 'free', 48, 11).hi < d.lo
    return I(lo.lo, hi.hi)


def field(t, y, e, power):
    """Return the jets for d(mu,Y,u,b)/ds, s=z1-z. t denotes z."""
    mu, Y, _, b = y
    def const(value):
        return Jet([value]+[zero]*(len(t.a)-1))
    unit, twice, tension = map(const, (one, two, B))
    zz, bb = t*t, b*b
    sigma = tension+Y*zz*zz
    H = (sigma*sigma-unit-zz+mu*zz*zz).root()
    x = sigma+H
    clock = unit/(H*x)
    if power == 'max':
        A = (one+e*e).root()
        D = (const(one+e*e)-mu/const(e*e)).root()
        P = const(two*e)*D*D*(const(A)-D)*(const(four)*D-const(two*A-one/A))
    else:
        P = const(point(power))
    loss = P*clock
    return (const(zero)-loss, loss/(twice*x), clock, (unit+bb-mu*bb*bb)*clock/twice)


def jets(z, state, e, power, order):
    y = [Jet([v]) for v in state]
    for j in range(order):
        t = Jet(([z,-one]+[zero]*j)[:j+1])
        rhs = field(t, y, e, power)
        for v, f in zip(y, rhs, strict=True):
            v.a.append(f.a[j]/num(j+1))
    return y


def solve(e0, power='max', terminal=6, steps=64, order=9):
    """terminal=0 stands for infinite radius. All quantities are intervals."""
    e, z1 = point(e0), first(e0)
    finish = zero if terminal == 0 else one/point(terminal)
    h = (z1-finish)/num(steps)
    assert h.lo > 0
    state = [eight,zero,zero,z1]
    for i in range(steps):
        z = z1-num(i)*h
        interval = I(z.lo-h.hi,z.hi)
        # A first-exit test for the entire step, including the formal
        # continuation of b when it has crossed the emitter.
        speed = (40,14,3,3)
        tube = [q+I(-k*h.hi,k*h.hi) for q,k in zip(state,speed,strict=True)]
        top = jets(interval,tube,e,power,order)
        for p,k in zip(top,speed,strict=True):
            assert p.a[1].inside(-k,k)
        local = jets(z,state,e,power,order-1)
        for j,(a,r) in enumerate(zip(local,top,strict=True)):
            y = r.a[order]
            for term in reversed(a.a):
                y = term+h*y
            state[j] = y
        assert state[0].lo > 0
    return tuple(state)


def bracket(name, value, left, right):
    assert value.inside(Q(left), Q(right)), (name, value.show())
    print(name, value.show(), flush=True)


def cutoffs():
    for wall,mode,left,right in (
        (6, 'max', '1.81750538160','1.81750538161'),
        (6, '0',   '1.83621023268','1.83621023269'),
        (0, 'max', '1.73908182773','1.73908182774'),
        (0, '0',   '1.76526087168','1.76526087169'),
    ):
        for side, e in enumerate((left, right)):
            m, Y, u, b = solve(e, mode, wall)
            margin = b-one/point(e)
            print('wall', wall or 'infinity', 'power', mode, 'e', e,
                  'b-1/e', margin.show(), flush=True)
            assert margin.lo > 0 if side else margin.hi < 0
            if wall == 6 and mode == 'max':
                bracket('Full power Y',Y,'1.0415891505','1.0415891507')


def example():
    _, Y, u, b = solve('1.8')
    bracket('At 6, full power Y',Y,'.93104480264','.93104480267')
    bracket('Active u at 6',u,'.29484362154','.29484362158')
    bracket('Inward radius at last contributing emission',one/b,'1.85978464221','1.85978464225')
    for j, a in enumerate(('7.47206705','7.47206707')):
        _, _, t, q = solve('1.8','max',a)
        test = q-one/point('1.8')
        print('Wall at',a,'b-1/e',test.show(),flush=True)
        assert test.lo > 0 if j else test.hi < 0
        bracket('Active clock',t,'.33560525','.33560527')
    m, _, u, b = solve('1.8','16')
    bracket('Auxiliary mass',m,'3.26','3.28')
    bracket('Auxiliary inward radius',one/b,'1.83099','1.83100')



def end_budget():
    for e0 in ('1.8','2'):
        m, Y, u, _ = solve(e0, terminal=0, steps=128)
        e = point(e0)
        A = (one+e*e).root()
        D0, D = (A*A-eight/(e*e)).root(), (A*A-m/(e*e)).root()
        remaining = (A-D)/(A-D0)
        unrestricted = four/(B+num(15).root()/eight)
        print('Asymptotic budget, e =',e0)
        expected = {
            '1.8': (('2.71293794287','2.71293794290'),
                    ('1.62516428797','1.62516428800'),
                    ('.49612753003','.49612753004'),
                    ('.29447545365','.29447545367'),
                    ('.65377227543','.65377227545')),
            '2':   (('.78883394855','.78883394863'),
                    ('2.18185118263','2.18185118266'),
                    ('.58700103144','.58700103146'),
                    ('.08837152779','.08837152781'),
                    ('.87771668556','.87771668558')),
        }
        for label, value, pair in zip(('Mass','Y','Active u','Proper fraction left','Yield ratio'),
                                      (m,Y,u,remaining,Y/unrestricted),expected[e0],strict=True):
            bracket(label,value,*pair)
    # The earlier adjoint margins use the same bound on integral z^4 ds
    # and the same low-mass cap at mu=.72. The new mass floor exceeds .788.
    source = launch.with_name('limit.py')
    assert sha256(source.read_bytes()).hexdigest() == '4e630304bb4aecf04682d573dbe3726282e2a017de99474dc7342a90e107e533'
    run_path(str(source))['check_adjoint']()
    assert Q(1,2)**5/5 == Q(1,160)
    assert Q('3.24')/Q('18.1') > Q('1.4')/8 > Q('.174')
    assert Q('.174')*Q('.271') > Q('.046')
    print('Adjoint margins through infinite radius passed.')


if __name__ == '__main__':
    end_budget()
    example()
    cutoffs()
    print('All reply bounds passed.')
