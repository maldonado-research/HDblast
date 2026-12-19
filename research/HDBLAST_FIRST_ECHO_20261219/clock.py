"""Radial timing in emitter proper time. Independent RK4, Python 3.12+."""
from math import exp, sqrt

e, B = 1.8, 9/8
A = sqrt(1+e**2)
g = 3*A/e-e/A
sigma0 = (A-sqrt(A**2-8/e**2))/(2*e)
initial = (0.40539201703575862, 0.)  # inverse radius at first receipt, Y


def source(u):
    sigma = g/(8+(g/sigma0-8)*exp(g*u))
    b = A-2*e*sigma
    return sigma, b, e**2*(A**2-b**2)


def wall(u, state):
    z, Y = state[:2]
    sigma, b, mass = source(u)
    tension = B+Y*z**4
    H = sqrt(tension**2-1-z*z+mass*z**4)
    x = tension+H
    rates = (-x*H/b, 2*e**3*b*sigma*(g-8*sigma)/x)
    if len(state) == 3:
        return rates+(x/(z*b),)
    return rates


def ray(u, state):
    y, amp = state  # amp = minus partial derivative of y in departure label
    _, b, mass = source(u)
    return (1+y*y-mass*y**4)/(2*b), (y-2*mass*y**3)*amp/b


def step(field, u, state, h):
    def shift(vec, weight):
        return tuple(x+weight*k for x,k in zip(state,vec,strict=True))
    k1 = field(u, state)
    k2 = field(u+h/2, shift(k1,h/2))
    k3 = field(u+h/2, shift(k2,h/2))
    k4 = field(u+h, shift(k3,h))
    return shift((a+2*(b+c)+d for a,b,c,d in zip(k1,k2,k3,k4,strict=True)), h/6)


def event(field, u, state, h, error):
    """Step in either direction to the first zero, then bisect the final step."""
    sign = error(state)
    for _ in range(int(4/abs(h))):
        new = step(field,u,state,h)
        if sign*error(new) <= 0:
            lo, hi = 0., h
            for _ in range(48):
                mid = (lo+hi)/2
                if sign*error(step(field,u,state,mid)) > 0:
                    lo = mid
                else:
                    hi = mid
            return u+hi, step(field,u,state,hi)
        u, state = u+h, new
    raise ArithmeticError("Event not found")


def solve(h):
    def receiver(u, age=False):
        state = initial+(0.,) if age else initial
        i = int(u/h)
        for j in range(i):
            state = step(wall,j*h,state,h)
        return step(wall,i*h,state,u-i*h)

    def arrival(d):
        z, Y = receiver(d)
        amp = ray(d,(z,0.))[0]-wall(d,(z,Y))[0]
        v, end = event(ray,d,(z,amp),h,lambda row: row[0]-1/e)
        return v, end[1]/ray(v,end)[0]

    def departure(u):
        # Run the ray backwards from the emitter to the moving wall.
        def backward(t, row):
            return wall(t,row[:2])+ray(t,(row[2],0.))[:1]
        return event(backward,u,receiver(u)+(1/e,),-h,lambda row: row[2]-row[0])[0]

    cutoff, end = event(wall,0.,initial,h,lambda row: row[0])
    first = arrival(0.)[0]
    last = departure(cutoff)
    _, derivative = arrival(last)
    pole = -1/(derivative*wall(cutoff,end)[0])
    rows = dict(cutoff=cutoff, first=first, last=last, slope=derivative,
                pole=pole, Y_limit=end[1], Y_first=receiver(first)[1]/end[1],
                second=arrival(first)[0], limiting_arrival=arrival(cutoff)[0])
    for label, u in (("early",.65), ("limit",cutoff)):
        d = departure(u)
        z, Y, age = receiver(d, age=True)
        rows.update({label+"_d":d, label+"_radius":1/z, label+"_age":age,
                     label+"_fraction":Y/end[1]})
        assert abs(arrival(d)[0]-u) < 2e-10
    z, Y, age = receiver(.65, age=True)
    rows.update(radius65=1/z, age65=age, fraction65=Y/end[1])

    # Rounded E4_u inputs from HDBLAST_RECEIVER_TIDES_20261219/cases.csv,
    # followed by the radius-six label.
    for d in (.274827282, .310512369, .312236860, .313265230, .341034743,
              .436969434986941768):
        rows[f"wall {d:.9f}"] = arrival(d)[0]

    for delta in (1e-3, 1e-5):
        reply = arrival(last-delta)[0]
        scaled = delta/receiver(reply)[0]
        rows[f"scaled {delta:g}"] = scaled
        assert abs(scaled-pole) < delta
    return rows


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    coarse, fine = solve(1/1024), solve(1/2048)
    print(f"{'quantity':<22} {'estimate':>19} {'step change':>13}")
    for name, value in fine.items():
        change = abs(value-coarse[name])
        print(f"{name:<22} {value:19.14f} {change:13.3g}")
        assert change < (2e-8 if name.startswith("scaled") else 2e-9)
