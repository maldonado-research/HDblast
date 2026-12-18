"""First return of a radial test signal in the outgoing Vaidya gap.

Run python3 -I -B independent.py with Python 3.10+ and mpmath 1.3.0.
The retarded clock is zero on the first emitted ray. The receiver starts
at 2 on the common vacuum time slice and absorbs the outgoing radiation.
The reflected signal is a causal probe with zero stress. Full power is
continued for the saturated branch. All later events are on the assumed
unperturbed background. The coincident-radius limit e=2 is used only for
the receiver and emitter clocks and yields. The timing checks are numerical,
without interval bounds or a proof of uniqueness of the crossing radii.
"""
from typing import NamedTuple

from mpmath import mp


class Event(NamedTuple):
    u: mp.mpf
    D: mp.mpf
    z: mp.mpf                # inverse receiver radius
    Y: mp.mpf
    w: mp.mpf                # inverse radius of the inward null ray
    tau: mp.mpf              # proper time at the source


def stationary_time(r0, r1, mass):
    return mp.quad(lambda r: 1/(1+r*r-mass/r**2), [r0, r1])


def coast(z, start, mass=8, Y=0):
    """Retarded time for a receiver with constant mass and comoving yield."""
    def integrand(q):
        b = mp.mpf(9)/8+Y*q**4
        H = mp.sqrt(b*b-1-q*q+mass*q**4)
        return 1/(H*(b+H))
    return mp.quad(integrand, [z, start])


def first(e):
    """First reception from the common vacuum launch slice."""
    if e == 2:
        # Formal limit of zero launch separation. There is no inward leg.
        return Event(mp.zero, mp.sqrt(3), mp.one/2, mp.zero, mp.nan, mp.zero)
    gap = stationary_time(e, 2, 8)

    def residual(z):
        return coast(z, mp.mpf(1)/2)-gap

    z = mp.findroot(residual, (mp.mpf(1)/4, mp.mpf(1)/2))
    A = mp.sqrt(1+e*e)
    D = mp.sqrt(A*A-8/e**2)
    if not (4*D > 2*A-1/A and 0 < z < mp.mpf(1)/2):
        raise ArithmeticError('Inactive or inadmissible launch')
    return Event(mp.zero, D, z, mp.zero, z, mp.zero)


def taylor(e, start, order, tracking_ray, tracking_wall):
    """Taylor coefficients in elapsed retarded time about start.u.

    D'=D(A-D)(4D-C)/e, mu=e^2(A^2-D^2), tau'=D.
    z'=-x H, x Y'=e^2 D D', x=B+Y z^4+H.
    An inward null curve satisfies dr/du=-f/2, w'=(1+w^2-mu w^4)/2.
    """
    B = mp.mpf(9)/8
    A = mp.sqrt(1+e*e)
    C = 2*A-1/A
    D, z, Y, w, tau = ([v] for v in start[1:])
    DA, mu, P = [], [], []
    z2, z4, sigma, H, x, Yp = [], [], [], [], [], []
    w2, w4 = [], []

    for n in range(order):
        one = int(n == 0)

        def product(a, b):
            return mp.fdot(a[:n+1], b[n::-1])

        square = product(D, D)
        DA.append(A*D[n]-square)
        mu.append(e**2*(A*A*one-square))
        P.append((4*product(D, DA)-C*DA[n])/e)
        if tracking_wall:
            z2.append(product(z, z))
            z4.append(product(z2, z2))
            sigma.append(B*one+product(Y, z4))
            h2 = product(sigma, sigma)-one-z2[n]+product(mu, z4)
            H.append(mp.sqrt(h2) if n == 0 else
                     (h2-mp.fdot(H[1:], H[:0:-1]))/(2*H[0]))
            x.append(sigma[n]+H[n])
            Yp.append((e**2*product(D, P)-mp.fdot(x[1:], Yp[::-1]))/x[0])
            z.append(-product(x, H)/(n+1))
            Y.append(Yp[n]/(n+1))
        if tracking_ray:
            w2.append(product(w, w))
            w4.append(product(w2, w2))
            w.append((one+w2[n]-product(mu, w4))/(2*(n+1)))
        D.append(P[n]/(n+1))
        tau.append(D[n]/(n+1))
    return tuple(c[::-1] for c in (D, z, Y, w, tau))


def events(e, order, infinity=False):
    """Stop each trajectory at its endpoint. They share only the mass clock."""
    start = first(e)
    result = {'first': start}
    step = mp.one/(32 if e == 2 else 16)
    targets = {'six': (1, mp.mpf(1)/6)}
    if e < 2:
        targets['return'] = (3, 1/e)
    if infinity:
        targets['limit'] = (1, mp.zero)
    for _ in range(24):
        coefs = taylor(e, start, order, 'return' in targets,
                       'six' in targets or 'limit' in targets)

        def at(t):
            return Event(start.u+t, *(mp.polyval(c, t) for c in coefs))

        end = at(step)
        for label, (i, target) in list(targets.items()):
            if (start[i+1]-target)*(end[i+1]-target) <= 0:
                t = mp.findroot(lambda v: mp.polyval(coefs[i], v)-target, (0, step))
                if not 0 <= t <= step:
                    raise ArithmeticError('Event outside step')
                result[label] = at(t)
                del targets[label]
        if not targets:
            # After an endpoint its coordinate has no physical use.
            for k, data in result.items():
                if 'return' in result and data.u > result['return'].u:
                    data = data._replace(w=mp.nan)
                if data.u > result['limit' if infinity else 'six'].u:
                    data = data._replace(z=mp.nan, Y=mp.nan)
                result[k] = data
            return result
        start = end
    raise ArithmeticError('Missing endpoint')


def switched_off(e, six):
    """Continue with constant mass after the last emission received by six."""
    mass = e**2*(1+e**2-six.D**2)
    remaining = 2*stationary_time(e, 1/six.w, mass)
    z = mp.findroot(lambda q: coast(q, six.z, mass, six.Y)-remaining,
                    (mp.zero, six.z))
    if not 0 < z < six.z:
        raise ArithmeticError('Post-terminal reception')
    return six.u+remaining, 1/z


def gap(e, label, order):
    """Return time minus terminal emission time. Order zero means vacuum."""
    if not order:
        q = first(e).z
        z = mp.mpf(1)/6 if label == 'six' else mp.zero
        return 2*stationary_time(e, 1/q, 8)-coast(z, q)
    data = events(e, order, label == 'limit')
    return data['return'].u-data[label].u


def crossings():
    print('Background, target, crossing radius, absolute timing mismatch')
    for label, seeds in (('six', ('1.81', '1.85')), ('limit', ('1.72', '1.78'))):
        for name, order, refined in (('vacuum', 0, 0), ('saturated', 45, 60)):
            e = mp.findroot(lambda r: gap(r, label, order), tuple(map(mp.mpf, seeds)),
                            tol=mp.mpf('1e-26'))
            eps = mp.mpf('1e-20')
            error = abs(gap(e, label, refined))
            if not (error < mp.mpf('1e-25') and
                    gap(e-eps, label, refined) > 0 > gap(e+eps, label, refined)):
                raise ArithmeticError('Crossing refinement')
            print(name, label, mp.nstr(e, 25), mp.nstr(error, 5))
            if order and label == 'six':
                print('Y at the saturated crossing for six',
                      mp.nstr(events(e, refined)['six'].Y, 25))


def asymptotic(e, data):
    """Values at the last retarded label accessible as z tends to zero."""
    A = mp.sqrt(1+e**2)
    D0 = data['first'].D
    end = data['limit']
    mass = e**2*(A**2-end.D**2)
    remaining = (A-end.D)/(A-D0)
    unrestricted = 4/(mp.mpf(9)/8+mp.sqrt(15)/8)
    return end.u, mass, end.Y, remaining, end.Y/unrestricted


def report_limit(e, low, high):
    coarse, fine = asymptotic(e, low), asymptotic(e, high)
    change = max(abs(a-b) for a, b in zip(coarse, fine))
    u, mass, Y, remaining, ratio = fine
    if not (change < mp.mpf('1e-25') and 0 < mass < 8 and
            Y > high['six'].Y and 0 < remaining < 1 and 0 < ratio < 1):
        raise ArithmeticError('Infinite-radius refinement or range')
    A = mp.sqrt(1+e**2)
    C = 2*A-1/A
    clock = mp.quad(lambda D: e/(D*(A-D)*(4*D-C)), [high['first'].D, high['limit'].D])
    if not abs(clock-u) < mp.mpf('1e-33'):
        raise ArithmeticError('Infinite-radius mass clock')
    print('Saturated infinite-radius values at', 'formal e = 2' if e == 2 else 'e = 1.8')
    print('Elapsed u, residual mass, Y, source energy fraction left, Y / unrestricted Y')
    print(*(mp.nstr(v, 25) for v in fine))
    print('Maximum change, orders 40 to 60', mp.nstr(change, 5))


def central():
    e = mp.mpf(9)/5
    low = events(e, 40, True)
    high = events(e, 60, True)
    first_light, six, ret, limit = (high[k] for k in ('first', 'six', 'return', 'limit'))
    delta = max(abs(a-b) for k in high for a, b in zip(low[k], high[k])
                if mp.isfinite(b))
    if not (delta < mp.mpf('1e-25') and six.u < ret.u < limit.u
            and 1/six.w > e and 1/ret.z > 6):
        raise ArithmeticError('Central timing or refinement')
    A = mp.sqrt(1+e**2)
    C = 2*A-1/A
    for event in (six, ret):
        u = mp.quad(lambda D: e/(D*(A-D)*(4*D-C)), [first_light.D, event.D])
        if not abs(u-event.u) < mp.mpf('1e-33'):
            raise ArithmeticError('Independent mass clock')
    print('At e = 1.8, first reception radius', mp.nstr(1/first_light.z, 25))
    print('Maximum change, orders 40 to 60', mp.nstr(delta, 5))
    print('u6, u_return, u_infinity', *(mp.nstr(v.u, 25) for v in (six, ret, limit)))
    print('tau6, tau_return', *(mp.nstr(v.tau, 25) for v in (six, ret)))
    print('Inward radius at u6', mp.nstr(1/six.w, 25))
    print('Receiver radius for immediate reply', mp.nstr(1/ret.z, 25))
    print('If switched off at u6, return time and receiver radius for reply',
          *(mp.nstr(v, 25) for v in switched_off(e, six)))
    report_limit(e, low, high)
    edge = mp.mpf(2)
    report_limit(edge, events(edge, 40, True), events(edge, 60, True))


if __name__ == '__main__':
    with mp.workdps(55):
        central()
        crossings()
