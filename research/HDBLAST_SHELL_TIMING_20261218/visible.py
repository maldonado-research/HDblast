"""Independent floating-point test of the closed conversion example in visible.md."""
from math import sqrt, log, exp, cos, sin, fsum

B, AF = 9/8, 6.


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def mass_budget(b):
    return 4/(B+sqrt(B*B-1-b**-2+8/b**4))


def free_clock(b, n):
    # Composite Simpson quadrature in reciprocal radius.
    y = mass_budget(b)
    u, du = 1/AF, (1/b-1/AF)/n
    def inv_h(t):
        return ((B+y*t**4)**2-1-t*t)**(-.5)
    return du/3*fsum((1 if j in (0,n) else 2*(1+j%2))*inv_h(u+j*du)
                     for j in range(n+1))


def fraction(eta, gamma, omega, delta):
    # Exponential of the 2 by 2 real mixing and damping matrix.
    k = (delta-gamma)/2
    d2 = k*k-omega*omega
    if d2 > 0:
        d = sqrt(d2)
        factor = ((1+k/d)*exp(d*eta)+(1-k/d)*exp(-d*eta))/2
    elif d2 < 0:
        d = sqrt(-d2)
        factor = cos(d*eta)+k*sin(d*eta)/d
    else:
        factor = 1+k*eta
    return (1-exp(-(3*gamma+delta)*eta/2)*factor)/2


def integrate(b, gamma, omega, delta, n):
    # Evolve unscaled physical energy densities and expansion in N.
    # Also integrate the forward, inverse and signed coherent comoving inputs.
    r = mass_budget(b)/b**4
    h = sqrt(B**2-1-b**-2+8/b**4)-r
    state = (h, r, 0., 0., 0., 0., 0., 0.)
    dn = log(AF/b)/n

    def rhs(x, s):
        a = b*exp(x)
        h, hidden, vis, y = s[:4]
        total = hidden+vis
        dclock = 1/(a*h)
        forward, inverse = gamma*hidden*dclock, gamma*vis*dclock
        mix = -.5*omega*y*dclock
        net = forward-inverse+mix
        return (a**-2/h-4*(B+total)*total/h,
                -4*hidden-net, -4*vis+net,
                -4*y-((gamma+delta)*y+omega*(hidden-vis))*dclock,
                dclock, a**4*forward, a**4*inverse, a**4*mix)

    def shifted(s, ds, scale):
        return tuple(v+scale*dv for v, dv in zip(s, ds))

    for i in range(n):
        x = i*dn
        k1 = rhs(x, state)
        k2 = rhs(x+dn/2, shifted(state, k1, dn/2))
        k3 = rhs(x+dn/2, shifted(state, k2, dn/2))
        k4 = rhs(x+dn, shifted(state, k3, dn))
        state = tuple(v+dn/6*(k+2*l+2*m+p)
                      for v, k, l, m, p in zip(state, k1, k2, k3, k4))
        h, hidden, vis, y = state[:4]
        check(h>0 and min(hidden, vis)>=-1e-13 and
              4*hidden*vis-y*y>=-2e-13, 'branch or positivity')
    h, hidden, vis, y, elapsed, plus, minus, coherent = state
    check(abs(h*h+1+AF**-2-(B+hidden+vis)**2)<1e-10, 'constraint')
    check(abs(AF**4*(hidden+vis)-mass_budget(b))<2e-9, 'dilution')
    check(abs(AF**4*vis-plus+minus-coherent)<2e-9, 'transfer by channel')
    return vis, elapsed, plus, minus, coherent


def main():
    print('b, exchange, mixing, dephasing, clock, visible fraction, visible density')
    largest = 0
    for b in (2., 2.265, 4., 6.):
        eta = free_clock(b, 512)
        check(abs(eta-free_clock(b, 1024)) < 2e-11, 'clock quadrature')
        for g, w, d in [(1, 4, 1), (1, 0, 1), (0, 4, 0), (1, 4, 9), (1, 4, 17), (0, 0, 1)]:
            p = fraction(eta, g, w, d)
            expected = mass_budget(b)*p/AF**4
            print(b, g, w, d, '%.10f %.10f %.12f' % (eta,p,expected))
            for steps in (512, 1024):
                v, elapsed, plus, minus, mix = integrate(b, g, w, d, steps)
                largest = max(largest,abs(v-expected))
                check(abs(elapsed-eta)<2e-10 and abs(v-expected)<2e-11, 'evolution')
                if g == 1 and b<AF:
                    check(plus>0 and minus>0, 'inverse term')
            if w == 4 and d == 1:
                print('  forward, inverse, coherent (comoving)', plus, minus, mix)
    print('Largest absolute density error', largest)


if __name__ == '__main__':
    main()
