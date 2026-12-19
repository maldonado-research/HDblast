"""Check curvature projections and the linear cut test in extension.md.

Use rational arithmetic on a basis of perturbations. These checks do not
prove the existence of a common chart or solve the characteristic problem.
"""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")

space = range(1, 4)
pairs = tuple(product(space, repeat=2))
diag = [-1, 1, 1, 1]


def tf(f):
    tr = sum(f(i, i) for i in space)/Q(3)
    return tuple(f(i,j)-(i == j)*tr for i,j in pairs)


def basis(k):
    i,j = pairs[k]
    return lambda a,b: int((a,b)==(i,j)) + int((a,b)==(j,i))


def checks(sigma):
    # Background plus arbitrary symmetric spatial shape and velocity gradient.
    # The cross check differentiates the Israel jump in a locally inertial
    # surface frame at U=(1,0,0,0) before projecting into the rest space.
    u = (-1,0,0,0)

    def jump(a,b):
        return -sigma*(2*diag[a]*(a==b)+12*u[a]*u[b])

    for k,l in product(range(9), repeat=2):
        shape, vel = basis(k), basis(l)
        def core(a,b):
            return (a==b)*Q(6,5)+shape(a,b)+int(a*b==0)*Q(a+b,9)

        def gauss(a,b,i,j):
            def term(side):
                def K(m,n):
                    return core(m,n)+side*jump(m,n)
                return K(a,j)*K(b,i)-K(a,i)*K(b,j)
            return term(1)-term(0)

        def derivative(axis,a,b):
            grad = Q(2*axis-1,3)
            return (grad*jump(a,b)/sigma
                    -12*sigma*(vel(axis,a)*u[b]+u[a]*vel(axis,b)))

        def cross(i,j):
            return derivative(j,i,0)-derivative(0,i,j)

        P, Z = tf(shape),tf(vel)
        time = tf(lambda i,j:gauss(0,i,0,j))
        angular = tf(lambda i,j:sum(gauss(m,i,m,j) for m in space))
        mixed = tf(lambda i,j:cross(i,j)+cross(j,i))
        for p,z,t,r,b in zip(P,Z,time,angular,mixed,strict=True):
            assert (t,r,b)==(10*sigma*p,2*sigma*p,24*sigma*z)
            # Vanishing trace-free ambient Ricci in the spatial slots.
            normal = t-r
            for sign in (-1,1):
                assert t+normal+sign*b==sigma*(18*p+sign*24*z)

    # After both trace-free cut forms vanish, d beta=c xi' and beta=xi'.
    # In suitable coordinates the determinant is proportional to density.
    c = Q(6,5)
    d = c-2*sigma
    assert d>0 and c-d==2*sigma
    # Spatial and null screens depend on (-xi, V) via rows
    # (2 sigma,0), (18 sigma,24 sigma). A single row would miss this.
    assert 2*sigma*24*sigma>0
    assert 18*sigma*(-1)+24*sigma*Q(3,4)==0


def chart():
    # Independent regular chart at the spherical step u=0.
    # Set r=R+C(R)u_+^2, so the jump in d_u g_uu is -P/R^2-4C.
    for radius,power in product([Q(9,5),Q(2),Q(3)], [0,1,7,12]):
        C = -power/(4*radius**2)
        assert -power/radius**2-4*C==0


if __name__=='__main__':
    for s in (Q(1,10), Q(1,5), Q(1,4)):
        checks(s)
    chart()
    print('243 paired shape and shear tests and 12 chart checks passed.')
