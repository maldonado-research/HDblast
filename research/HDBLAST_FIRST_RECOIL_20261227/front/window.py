"""Force-deficit horizon in a straight scalar guide. Standard library only."""
from fractions import Fraction as F
from math import cos, factorial, fsum, pi, sin

if not __debug__:
    raise SystemExit("Enable assertions")

# Target interval from the earlier pressure integration at launch age .10001.
dlo, dhi = F('.000485626'), F('.000485627')
N = 1300000
e = F('1.8')
pi_lo = F('3.14159265358979')
pi_hi = F('3.14159265358980')
klo, khi = 2/pi_hi, 2/pi_lo
l_lo, l_hi = klo**2, khi**2
c_lo = 2*klo**4*(F('1.5')-2*khi)
c_hi = 2*khi**4*(F('1.5')-2*klo)
b_lo = 4*l_lo*(klo-F('.5'))
b_hi = 4*l_hi*(khi-F('.5'))
assert 0 < b_lo < b_hi < 1
assert 0 < c_lo < c_hi < F(1,12)

def scaled(n,t):
    return (n*n-1)*(F(t)/e)**2

def bracket(z,d):
    # Numerical enclosures for the bounds in window.md.
    assert 0 < z < F('.0024') and 0 < d < F('.00049')
    h = z/48 + d/2
    gap = 8*l_lo/9-2*h
    assert gap > F('.35')
    low = l_lo-d*b_hi/2-z*c_hi/4
    high = l_hi-d*b_lo/2-z*c_lo/4 + h*h/gap
    r = z*z/192
    assert F('.289')**2 > F(1,12)
    err = d*r + r*(F('.289')*z+r)/2
    assert l_lo-d*b_hi/2-z*c_hi/2 > F('.40')
    return z*low/2-d-err, z*high/2-d+err

def cosine_sample(z, steps):
    """Separate floating-point check using binomial expansion and Simpson sums."""
    assert steps > 0 and steps % 2 == 0
    def pair(i):
        w = pi*i/(2*steps)
        v = cos(w)
        field = sin(w)*2/pi
        polynomial, coefficient, force = 0, 1, v
        for j in range(1,7):
            polynomial += (-1)**(j-1)*w**(2*j-2)/factorial(2*j-2)
            # binom(1/2,j) z^j V^(2j) acting on the cosine.
            coefficient *= (1.5-j)/j*(-z)*(2/pi)**2
            force += coefficient*(v-polynomial)
        weight = 1 if i in (0,steps) else 4 if i%2 else 2
        return weight*v*force, weight*(v*v+force*force-z*field*field)/2
    energy, impulse = map(fsum,zip(*(pair(i) for i in range(steps+1))))
    return 1-impulse/energy

if __name__=='__main__':
    t0 = '6.779030e-8'
    t1 = '6.779040e-8'
    lower = scaled(N,t0)
    upper = scaled(N,t1)
    assert lower < upper
    no = bracket(lower,dlo)[1]
    yes = bracket(upper,dhi)[0]
    small = bracket(scaled(2,t1),dlo)[1]
    assert no < 0 < yes and small < 0
    print('Upper bound on normalized target difference at',t0,float(no))
    print('Cosine lower bound on normalized target difference at',t1,float(yes))
    print('Low-degree upper bound at',t1,float(small))
    # Independent general completion-of-the-square bound.
    z = scaled(N,'5e-8')
    assert l_hi*z < F('.000265')*(2-F('.000265'))
    print('General short-window deficit below 0.000265 at 5e-8')
    for t,x in [(t0,lower),(t1,upper)]:
        a,b = [cosine_sample(float(x),n) for n in (64,128)]
        print('Sampled cosine deficit at',t,a,b)
        assert abs(a-b)<1e-13
        assert b < float(dlo) if t==t0 else b > float(dhi)
