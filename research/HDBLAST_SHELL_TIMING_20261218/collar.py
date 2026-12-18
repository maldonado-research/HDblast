"""Local Einstein constraints and curvature for matched beams and scalar data.

Ordinary Taylor coefficients in (proper wall time, signed normal distance).
Only compare quantities to the order supported after two differentiations.
"""
from fractions import Fraction as Q

DEG = 4


class Jet:
    def __init__(self, data):
        if not isinstance(data, dict):
            data = {(0, 0): data}
        self.c = {k: Q(v) for k, v in data.items() if v and sum(k) <= DEG}

    def __getitem__(self, key):
        return self.c.get(key, Q(0))

    def __add__(self, b):
        b = jet(b)
        return Jet({k: self[k] + b[k] for k in self.c.keys() | b.c.keys()})

    __radd__ = __add__

    def __neg__(self):
        return Jet({k: -v for k, v in self.c.items()})

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        res = {}
        for (i, j), v in self.c.items():
            for (m, n), w in jet(b).c.items():
                if i+j+m+n <= DEG:
                    key = (i+m, j+n)
                    res[key] = res.get(key, 0) + v*w
        return Jet(res)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = jet(other)
        inv = Jet(1 / b[0, 0])
        for _ in range(3):  # Double the number of correct degrees at each step.
            inv = inv * (2-b*inv)
        return self * inv

    def partial(self, axis):
        return Jet({(i-(axis == 0), j-(axis == 1)): v*(i, j)[axis]
                    for (i, j), v in self.c.items() if (i, j)[axis]})

    def t(self):
        return self.partial(0)

    def y(self):
        return self.partial(1)

    def integrate(self, axis):
        return Jet({(i+(axis == 0), j+(axis == 1)): v/((i, j)[axis]+1)
                    for (i, j), v in self.c.items()})


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def zero(z, msg, degree=DEG-2, boundary=False):
    for (i, j), v in z.c.items():
        if i+j <= degree and (not boundary or j == 0):
            raise ArithmeticError((msg, i, j, v))


def wall(I, O):
    B = Q(9, 8)
    a0, h0, R0, m0 = map(jet, (2, Q(3, 4), Q(1, 8), 4))
    a, h, R, m = a0, h0, R0, m0
    J, P = I*I-O*O, I*I+O*O
    for _ in range(DEG):
        s = B+R
        a2 = a*a
        a, h, R, m = (
            a0+(a*h).integrate(0),
            h0+(Jet(1)/a2-2*m/(a2*a2)-4*s*R-2*P).integrate(0),
            R0+(2*J-4*h*R).integrate(0),
            m0-4*(a2*a2*(s*J+h*P)).integrate(0))
    s = B+R
    zero(h*h-s*s+1+Jet(1)/(a*a)-m/(a*a*a*a), "wall Friedmann", DEG)
    return a, a*s, B-3*R, h+s


def matter(f, w, scalar):
    if scalar:
        return (f*f+w*w)*Q(1, 2), -f*w, (f*f-w*w)*Q(1, 2)
    # For the stream case f and w stand for d+ and d-.
    return f+w, f-w, Jet(0)


def collar(I, O, scalar):
    a, X0, K0, x = wall(I, O)
    y = Jet({(0, 1): 1})
    r0, l0 = a+X0*y, 1+K0*y
    f0, w0 = (I+O, O-I) if scalar else (I*I, O*O)
    r, l, f, w = r0, l0, f0, w0
    # Each iteration fixes at least one more normal power (t derivatives
    # preserve normal degree). Never recycle unsupported high total orders.
    for _ in range(DEG):
        X, Y, K = r.y(), r.t()/l, l.y()/l
        UY = Y.t()/l
        z = (1-X*X+Y*Y)/(r*r)
        rho, _, pt = matter(f, w, scalar)
        ryy = r*(2-2*rho+z)
        lyy = l*(6+6*pt-2*(ryy-UY+K*X)/r+z)
        if scalar:
            fy, wy = w.t()/l-K*f, f.t()/l+3*Y*f/r-(K+3*X/r)*w
        else:
            fy = -f.t()/l-(2*K+3*(X+Y)/r)*f
            wy = w.t()/l-(2*K+3*(X-Y)/r)*w
        r, l, f, w = (r0+ryy.integrate(1).integrate(1),
                      l0+lyy.integrate(1).integrate(1),
                      f0+fy.integrate(1), w0+wy.integrate(1))

    X, Y, K = r.y(), r.t()/l, l.y()/l
    uu, nn, un = Y.t()/l-K*X, X.y(), Y.y()
    z = (1-X*X+Y*Y)/(r*r)
    rho, j, pt = matter(f, w, scalar)
    zero(-3*nn/r+3*z+6-6*rho, 'UU')
    zero(-3*uu/r-3*z-6-6*rho, 'nn constraint')
    zero(-3*un/r+6*j, 'Un constraint')
    zero(l.y().y()/l+2*(nn-uu)/r-z-6-6*pt, 'angular')
    curvature = -2*l.y().y()/l-6*(nn-uu)/r+6*z
    zero(curvature+20+12*pt, 'curvature trace')
    zero(rho-I*I-O*O, 'boundary E and P', boundary=True)
    zero(j-I*I+O*O, 'boundary flux', boundary=True)
    if scalar and not O.c:
        zero(curvature.y()+36*x*I*I, 'one-sided curvature slope', 1, True)
    return curvature


if __name__ == '__main__':
    t = Jet({(1, 0): 1})
    I = Q(1, 4)+t/7-t*t/3
    for refl in (0, Q(1, 3), Q(-1, 3)):
        O = refl*I
        ray = collar(I, O, False)
        scalar = collar(I, O, True)
        zero(ray+20, 'streams')
        zero(scalar-ray+24*I*O, 'signed curvature contrast', boundary=True)
        print('O/I', refl, 'wall curvature (streams, scalar)',
              ray[0, 0], scalar[0, 0], 'normal derivatives', ray[0, 1], scalar[0, 1])
