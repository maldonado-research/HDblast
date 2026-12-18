"""Bulk identities in rational test metrics. Run python3 -I -B bulk.py."""
from fractions import Fraction as Q


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def derivative(fn):
    """Exact centered derivative at zero for polynomials of degree <= 8."""
    h = Q(1, 64)
    return sum(w*(fn(i*h)-fn(-i*h))
               for i, w in enumerate([672, -168, 32, -3], 1)) / (840*h)


def metric(data):
    # Base h=(-dt^2+dx^2)/f^2, f=1+c*t+d*x. Slice frame u=f*d/dt, s=f*d/dx.
    R, b, g, l, m, k, c, d = map(Q, data)

    def fields(t, x):
        f = 1+c*t+d*x
        r = R+b*t+g*x+(l*t*t+2*m*t*x+k*x*x)/2
        rt, rx = b+l*t+m*x, g+m*t+k*x
        u, v = f*rt, f*rx
        F = v*v-u*u
        common = f*(c*rt+d*rx)
        Htt, Hxx = f*f*l+common, f*f*k+common
        Htx = f*f*m+f*(d*rt+c*rx)
        # Orthonormal components of r^3(G-6g)/6. Base curvature 2(c^2-d^2).
        E = r**3+r*(1-F)/2-r*r*Hxx/2
        J = r*r*Htx/2
        P = -r**3-r*(1-F)/2-r*r*Htt/2
        W = -r**3+(d*d-c*c)*r**3/6+r*r*(Hxx-Htt)/3-r*(1-F)/6
        return dict(E=(E, J), P=(J, P), deficit=(E-J, J-P),
                    kodama=(v*E+u*J, v*J+u*P), radial=(u*E+v*J, u*J+v*P),
                    mass=r*r*(1+r*r-F), transverse=W, hessian=(Htt,Htx,Hxx))

    at = fields(Q(0), Q(0))
    E, J = at['E']
    P, W = at['P'][1], at['transverse']
    F = g*g-b*b
    mu = at['mass']

    def divergence(key):
        # sqrt(-h)=f^-2. u,s frame components convert with one factor of f.
        return (derivative(lambda t: fields(t, 0)[key][0])
                + derivative(lambda x: fields(0, x)[key][1])
                - c*at[key][0] - d*at[key][1])

    require(divergence('E') == d*J+c*P-3*W*b/R, 'energy')
    require(divergence('P') == d*E+c*J+3*W*g/R, 'momentum')
    require(divergence('deficit') == -d*(E-J)-c*(J-P)-3*W*(b+g)/R,
            'null multiplier')
    require(divergence('kodama') == 0, 'Kodama conservation')
    require(divergence('radial') ==
            (R+mu/R**3)*(P-E)-4*(E*P-J*J)/R**2+3*W*F/R, 'radial multiplier')
    mt = derivative(lambda t: fields(t, 0)['mass'])
    mx = derivative(lambda x: fields(0, x)['mass'])
    require((mx, -mt) == tuple(4*y for y in at['kodama']), 'mass current')
    hu, hx, hn = at['hessian']
    require(hu+2*hx+hn == -2*(E-2*J+P)/R**2, 'null focusing')

    for v, gamma in ((Q(-3, 5), Q(5, 4)), (Q(0), Q(1)), (Q(12, 13), Q(13, 5))):
        # Wall-frame tensor, all entries still multiplied by R^3.
        jw = gamma**2*((1+v*v)*J-v*(E+P))
        pw = gamma**2*(P-2*v*J+v*v*E)
        adot, s = gamma*(b+v*g), gamma*(g+v*b)
        require(gamma*(J-v*E) == gamma*(jw+v*pw), 'moving energy flux')
        require(gamma*(P-v*J) == gamma*(pw+v*jw), 'moving momentum flux')
        require(gamma*(J-P-v*(E-J)) == gamma*(1-v)*(jw-pw), 'deficit flux')
        require(gamma*(mt+v*mx) == -4*(s*jw+adot*pw), 'wall pressure work')
        t0, x0 = at['radial']
        require(gamma*(x0-v*t0) == adot*jw+s*pw, 'wall radial traction')

    # Independent test scalar jet in the same prescribed metric.
    # phi_x=w, phi_t=-w initially. Wave equation fixes phi_tt at the origin.
    w, wprime = Q(7, 5), Q(-2, 3)
    ptt = wprime+3*(g+b)*w/R
    def stress(t):
        u, z = (1+c*t)*(-w+t*ptt), (1+c*t)*(w-t*wprime)
        return (u*u-z*z)/2, (u+z)**2/2
    require(derivative(lambda t: stress(t)[0]) == -3*(b+g)*w*w/R,
            'scalar pressure slope')
    require(derivative(lambda t: derivative(lambda s: stress(t+s)[1])) ==
            9*((b+g)*w/R)**2, 'scalar deficit curvature')


def main():
    for n in range(9):
        require(derivative(lambda t: t**n) == int(n == 1), 'polynomial stencil')
    cases = ((2, 0, 1, 1, 2, -1, 0, 0),
             (3, 1, 2, -2, 1, 1, -1, 2),
             (1, -2, 1, 3, -2, 0, 3, 1),
             (2, -1, 1, -2, 0, 2, 1, -2))
    for data in cases:
        metric(data)
    print('Exact checks passed for 4 warped metrics, 12 moving or static frames,')
    print('both radial currents, pressure work, null focusing and scalar slopes.')


if __name__ == '__main__':
    main()
