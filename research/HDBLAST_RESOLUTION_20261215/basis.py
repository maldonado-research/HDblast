"""Certify independence of count, S>1 count and signed energy moments.

Self-contained interval calculation for the finite HDblast timing model.
All inequalities are tested on intervals before any display rounding.
"""
from fractions import Fraction
from itertools import product

from mpmath import iv, mp


mp.dps = 80
iv.dps = 100
F = iv.mpf
R, H = F(21)/50, F(83)/200
M, V, Q = F(21)/25, iv.sqrt(F(2499)/2500), 8
ETA = F(1)/10**8
BOTH = F([-1, 1])

# Row j has x times a polynomial in x², with increasing powers.
BASIS = (((-3, 9), 2),
         ((15, -110, 143), 8),
         ((-35, 455, -1365, 1105), 16))


def check_orthogonality():
    def moment(k):
        return Fraction(16, (2*k+1)*(2*k+3)*(2*k+5))
    for j, (coeff, _) in enumerate(BASIS, start=1):
        for k in range(j):
            assert sum(c*moment(i+k+1) for i,c in enumerate(coeff)) == 0


def polynomials(x):
    z = x*x
    values = []
    for coeff, denom in BASIS:
        poly = F(0)
        for c in reversed(coeff):
            poly = poly*z+c
        values.append(x*poly/denom)
    return values


def tests(x):
    # The last two rows give the even part of a constructive example.
    w = (1-x**2)**2
    return [w*p for p in polynomials(x)+[F(1),x*x]]


def legendre(n, x):
    prev, val = F(0), F(1)
    for j in range(1,n+1):
        prev, val = val, ((2*j-1)*x*val-(j-1)*prev)/j
    return val, prev


def gauss(n):
    # Verify n disjoint sign-changing brackets before using the quadrature.
    grid = []
    last = F(-1)
    for guess in mp.gauss_quadrature(n, 'legendre')[0]:
        a = F(str(guess))
        lo, hi = a-F('1e-58'), a+F('1e-58')
        assert last < lo and hi < 1
        assert legendre(n,lo)[0]*legendre(n,hi)[0] < 0
        z = F([lo.a,hi.b])
        p = legendre(n,z)[1]
        w = 2*(1-z**2)/(n*p)**2
        assert 0 < w < 1
        grid.append((z,w))
        last = hi
    return grid


def born(n=80):
    # tau = sqrt(y). Reparameterize the signed outgoing momentum separately
    # for all events and for S>1. There is no step function in the integrand.
    grid = gauss(n)
    lo, hi = iv.sqrt(R-H), iv.sqrt(R+H)
    radius = (hi-lo)/2
    k = Q*iv.sqrt(2*M)/2
    prefactor = M*Q**2*radius/(iv.pi*H)
    matrix = [[F(0) for _ in range(3)] for _ in range(5)]
    for u, wu in grid:
        tau = lo+radius*(1+u)
        y = tau**2
        D = 1+y
        row = tests((y-R)/H)
        values = [F(0),F(0),F(0)]
        for col, edge in enumerate((iv.sqrt(D),tau)):
            for z, wz in grid:
                outgoing = edge*z
                s = D-outgoing**2
                a = k*(tau-outgoing)
                denom = 2*a*(1-(a/iv.pi)**2)
                assert abs(denom)>0
                amp = iv.sin(a)/denom
                val = edge*wz*(s+V)*amp**2
                values[col] += val
                if col == 0:
                    values[2] += val*(s-1)
        for i,test in enumerate(row):
            for j,val in enumerate(values):
                matrix[i][j] += wu*prefactor*test*val
    # Uniform tensor Gauss error on the two Bernstein ellipses of parameter 2.
    err = 64*iv.exp(60)/2**(2*n)
    assert err < F('1e-19')
    return [[z+BOTH*err for z in row] for row in matrix]


def remainder(cells=2048):
    # Bound the entire open-channel absolute error measure, so the same bound
    # applies to all three columns since |S−1|≤1 and 0≤indicator(S>1)≤1.
    total = [F(0) for _ in range(5)]
    for i in range(cells):
        x = F([2*i-cells,2*i+2-cells])/cells
        y = R+H*x
        assert 0 < y < 1
        D = 1+y
        speed = iv.sqrt(2*y/M)
        opened = iv.sqrt(2*M*D)*(2*D/3+V)/(2*iv.pi)
        closed = iv.sqrt(2*M*(4-D))*(D+V+(4-D)/3)/(2*iv.pi)
        b = ETA*Q**2*(opened+closed)/(4*speed)
        assert 0 < b < F('.00002')
        error = Q**2*opened/(2*speed)*((1-b)**(-2)-1)
        for j,p in enumerate(tests(x)):
            total[j] += 2*abs(p)*error/cells
    return total


def det(m):
    (a,b,c),(d,e,f),(g,h,i) = m
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def corners(box):
    # The determinant is affine in each entry separately. Its range is inside
    # the hull of the 512 values at the corners of the entrywise enclosure.
    ends = [(z.a,z.b) for row in box for z in row]
    values = [det((v[:3],v[3:6],v[6:])) for v in product(*ends)]
    return F([min(d.a for d in values),max(d.b for d in values)])


def example(box, determinant):
    # Define the coefficients from the exact moments. Here we only need
    # enclosures. The first three rows act on odd polynomials.
    A = -box[3][2]/box[4][2]
    Z = F(16)/15 + 16*A/105
    count = (box[3][0]+A*box[4][0])/Z
    assert 28 < A < 29 and F('6.5') < count < F('6.6')
    above = (box[3][1]+A*box[4][1])/(box[3][0]+A*box[4][0])
    assert F('.579') < above < F('.581')
    print('Fraction with S>1',float(above.a),float(above.b))
    minors = []
    for i in range(3):
        a,b,_ = box[(i+1)%3]
        d,e,_ = box[(i+2)%3]
        minors.append(a*e-b*d)
    factor = 3000
    cells = 512
    maximum = F(0)
    for i in range(cells):
        x = F([i,i+1])/cells
        U = -sum(c*p for c,p in zip(minors,polynomials(x)))
        ratio = factor*abs(U)/(1+A*x*x)
        maximum = max(maximum,ratio.b)
    assert maximum < F('.9')
    ppb = 10**9*(1-V)*factor*(-determinant)/(Z*count)
    print('Relative perturbation upper estimate',float(maximum))
    print('Conditional magnitude in ppb',float(ppb.a),float(ppb.b))
    assert F('.32') < ppb < F('.54')


def main():
    check_orthogonality()
    matrix = born()
    eps = remainder()
    box = [[entry+BOTH*e for entry in row] for row,e in zip(matrix,eps)]
    for i,(row,e) in enumerate(zip(matrix,eps),start=1):
        print('Row',i,'Born estimates',*(float(z.mid) for z in row),
              'radius estimate',float(e.b))
    result = corners(box[:3])
    print('Enclosed determinant',float(result.a),float(result.b))
    assert F('-3.2e-8') < result < F('-1.9e-8')
    example(box,result)


if __name__=='__main__':
    main()
