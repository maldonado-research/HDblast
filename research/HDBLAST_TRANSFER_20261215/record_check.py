"""One normalized channel of the two-family model in detuning.md.

Compare a five-state ladder evolved in powers of a common coupling with a
two-time integral. Retain one specified pair of donor holes, bosons and
outgoing d momenta. This checks the sixth-order coefficient per record,
not the higher-order dynamics of the full mode network.
"""
from cmath import exp
from math import pi, sqrt, asinh, fsum, sin, cos


def subtract(x, y):
    return tuple(a-b for a, b in zip(x, y))


def phases(mass, gap, flat=False, duration=1.):
    """Physical phases evaluated at time duration*t, for 0 <= t <= 1."""
    q1, q2 = (-.5, .25, .125), (.375, -.375, -.375)
    b1, b2 = (-.125, .125, 0), (.125, 0, .125)
    c1, c2 = subtract(q1, b1), subtract(q2, b2)
    d1 = (.125, -.125, .125)
    d2 = subtract(c1, subtract(d1, c2))
    assert max(map(abs, b1+b2+d1)) < .25
    assert max(map(abs, c1+c2)) <= .75 and max(map(abs, d2)) <= 1.75
    def integral(mu, x):
        p = 2*pi*sqrt(sum(i*i for i in x))
        def anti(a):
            # Integral of sqrt(mu^2+p^2/a^2)-mu, avoiding cancellation.
            k = (p/a)**2
            return a*k/(sqrt(mu*mu+k)+mu)-p*asinh(p/(mu*a))
        def value(t):
            return 0 if flat else anti(1+t)-anti(1)
        return value
    a1, a2 = [integral(2*mass-gap, q) for q in (q1, q2)]
    b1, b2, c1, c2, d1, d2 = [integral(mass, x) for x in (b1, b2, c1, c2, d1, d2)]
    def phase(t):
        t *= duration
        x, y = c1(t), c2(t)
        return (exp(1j*(t*gap+b1(t)+x-a1(t))), exp(1j*(t*gap+b2(t)+y-a2(t))),
                exp(1j*(d1(t)+d2(t)-x-y)))
    return phase


def ladder(grid, scattering):
    # Series in gamma*duration, degrees 0..6. States are 0, 1, 2, 12, d.
    # Each link has unit modulus. The mean is divided by two donors.
    dt = 2/(len(grid)-1)
    def step(x, h):
        a, b, r = h
        r *= scattering
        ac, bc, rc = a.conjugate(), b.conjugate(), r.conjugate()
        out = [0j]*5
        for j in range(0, 30, 5):
            w, u, v, c, d = x[j:j+5]
            out.extend((-1j*(ac*u+bc*v), -1j*(a*w+bc*c), -1j*(b*w+ac*c),
                        -1j*(a*v+b*u+rc*d), -1j*r*c))
        return out
    def add(x, dx, a):
        return [v+a*d for v, d in zip(x, dx)]
    x = [1]+[0j]*34
    for i in range(0, len(grid)-1, 2):
        k1 = step(x,grid[i])
        k2 = step(add(x,k1,dt/2),grid[i+1])
        k3 = step(add(x,k2,dt/2),grid[i+1])
        k4 = step(add(x,k3,dt),grid[i+2])
        x = [y+dt*(a+2*b+2*c+d)/6 for y,a,b,c,d in zip(x,k1,k2,k3,k4)]
    def mean(k):
        return fsum(count*(x[5*i+j].conjugate()*x[5*(k-i)+j]).real/2
                    for i in range(k+1) for j,count in enumerate((0,1,1,2,2)))
    return [mean(k) for k in range(7)]


def bracket(grid):
    # Cumulative Simpson at pairs of nodes, in each of three nested integrals.
    def integrated(vals):
        x = [0j]
        for j in range(0, len(vals)-1, 2):
            x.append(x[-1]+(vals[j]+4*vals[j+1]+vals[j+2])/(3*(len(vals)-1)))
        return x
    h1,h2,r = zip(*grid)
    f1,f2 = integrated(h1),integrated(h2)
    p = integrated([a*b*c for a,b,c in zip(f1,f2,r[::2])])
    q = [z* (c*(2*a*b-f1[-1]*b-f2[-1]*a)).conjugate()
         for a,b,c,z in zip(f1[::2],f2[::2],r[::4],p)]
    return integrated(q)[-1].real


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for label, mass, gap, flat in [('resonant', 100, 0., True), ('return',100,2*pi,True),
                                   ('redshift',10**7,2*pi,False), ('stress',25,1.,False)]:
        h = phases(mass,gap,flat)
        last = None
        for n in (256,512,1024):
            grid = [h(i/(2*n)) for i in range(2*n+1)]
            diff = [a-b for a,b in zip(ladder(grid,1),ladder(grid,0))]
            assert max(map(abs,diff[:6])) < 1e-13
            independent = bracket(grid)
            if n == 1024:
                print(label, 'ladder', diff[6], 'bracket', independent,
                      'max change with refinement', max(abs(a-b) for a,b in zip(last,(diff[6],independent))))
                assert abs(independent-diff[6]) < 3e-12
                assert max(abs(a-b) for a,b in zip(last,(diff[6],independent))) < 2e-9
            last = diff[6],independent
        if label == 'resonant':
            assert abs(diff[6]+1/45) < 1e-10
        if label == 'return':
            assert abs(diff[6]-1/(2*pi)**4) < 1e-10
        if label == 'redshift':
            assert abs(diff[6]-1/(2*pi)**4) < 2*.0004/15
    # Check a return, both signs and the crossing bracket independently
    # of the interval proof. Scaled coefficients are per two donors.
    for T in (.35, .366, .368, .4, .7, 1.):
        x = 2*pi*T
        expected = ((x*x-8)*cos(x)-9*x*sin(x)-x*sin(2*x)-3*cos(2*x)+11)/x**6
        checked = []
        for flat in (True, False):
            h = phases(10**7,2*pi,flat,T)
            grid = [h(i/2048) for i in range(2049)]
            value = ladder(grid,1)[6]-ladder(grid,0)[6]
            assert abs(value-bracket(grid)) < 1e-10
            assert abs(value-expected) < (1e-10 if flat else 2*.0004*T/15)
            assert (value < 0) == (T <= .366)
            checked.append(value)
        print("T, trigonometric, constant gap and expanding ladder", T, expected, *checked)


if __name__ == '__main__':
    main()
