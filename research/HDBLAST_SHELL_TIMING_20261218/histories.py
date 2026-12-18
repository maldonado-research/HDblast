"""Deterministic multi-arrival checks for the two-label model, no external data."""
from itertools import combinations_with_replacement
from math import sqrt, cos, sin, exp, fsum

B, OPT, MAX = 9/8, 2.26522182558, .001074636593724282


def check(ok):
    if not ok:
        raise ArithmeticError("inconsistent mass, history or yield")


def clock(a, b, mu, Y, n):
    # Unforced segment with its own bulk mass and all radiation so far.
    if b == a:
        return 0.
    width = (1/a-1/b)/n
    def f(j):
        t = 1/b+j*width
        return ((B+Y*t**4)**2+mu*t**4-1-t*t)**(-.5)
    return width*fsum((1 if j in (0,n) else 2+2*(j%2))*f(j) for j in range(n+1))/3


def run(radii, n):
    # Spend equal shares of the starting bulk mass at specified radii.
    a, m, Y, z, y, t = 2., 8., 0., 0., 0., 0.
    events = []
    for j,b in enumerate((*radii, 6.)):
        check(a <= b <= 6)
        dt = clock(a,b,m,Y,n)
        t += dt
        e, c, s = exp(-2*dt), cos(4*dt), sin(4*dt)
        z,y = e*(c*z+s*y), e*(c*y-s*z)
        a = b
        if j < len(radii):
            sigma = B+Y/b**4
            H = sqrt(sigma**2+m/b**4-1-b**-2)
            after = 8*(len(radii)-j-1)/len(radii)
            deposit = (m-after)/(2*(sigma+H))
            m = after
            Y += deposit
            z += deposit
            events.append((deposit,t))
            check(abs((H-deposit/b**4)**2-(B+Y/b**4)**2+1+b**-2-m/b**4)<1e-13)
    indiv = fsum(d*(1-exp(-2*(t-u))*cos(4*(t-u)))/2 for d,u in events)
    check(abs(indiv-(Y-z)/2)<1e-13)
    return indiv/1296


def main():
    radii = (2., 2.1, 2.2, OPT, 2.5, 3., 4., 5., 6.)
    distinct, errors, outcomes = [], [], []
    for sequence in combinations_with_replacement(radii,4):
        rough = run(sequence,128)
        fine = run(sequence,256)
        outcomes.append((fine,sequence))
        errors.append(abs(fine-rough))
        if sequence[0] != sequence[-1]:
            distinct.append((fine,sequence))
    value, arg = max(outcomes)
    check(len(outcomes)==495 and len(distinct)==486 and arg==(OPT,)*4)
    check(abs(value-MAX)<1e-13 and max(distinct)[0]<MAX and max(errors)<1e-10)
    print('Equal mass shares, total histories',len(outcomes),'best',max(outcomes))
    print('Best with at least two distinct arrivals on this grid',max(distinct))
    print('Largest absolute refinement change',max(errors))
    for d in (.05,.005,.0005):
        split = run((OPT-d,OPT+d),1024)
        check(split < MAX)
        print('Two arrivals, half separation and relative deficit',d,1-split/MAX)


if __name__ == '__main__':
    main()
