"""A spherical change of schedule at fixed wall age. Python 3.12+, stdlib."""
from fractions import Fraction
from math import ceil, exp, factorial, sqrt


def inequalities():
    """Rational comparisons for the late-time bounds in radial.md."""
    q = Fraction
    e = q('1.8')
    al, ah = q('2.059126'), q('2.059127')
    dl = q('1.330738')
    assert al**2 < 1+e**2 < ah**2 and dl**2 < 1+e**2-8/e**2
    gl, gh = 3*al/e-e/al, 3*ah/e-e/ah
    sigma_hi = (ah-dl)/(2*e)
    assert gl > 8*sigma_hi > 0
    exponential_lo = sum((gl*q('.5049'))**k/factorial(k) for k in range(13))
    d = q('1.689')
    assert al-2*e*gh/(8+(gl/sigma_hi-8)*exponential_lo) > d
    cl, ch = 2*al-1/al, 2*ah-1/ah
    assert 32*d > 3*(4*ah+ch)
    assert (16*d*d-3*(4*ah+ch)*d+2*al*cl)/e > q('.25')
    z, x, h = q('.134'), q('1.588'), q('.463')
    assert z*q('7.47') > 1 and 20*z**2 < 1
    assert 4*h > 1 and 2+1/x < q('2.63')
    t = q('2.63')*z*z/(2*h)
    assert t < 1 and q('18.1')*z**4/(8*x*h*(1-t)) < q('.00105')


e, B = 1.8, 1.125
A = sqrt(1+e*e)
C = 2*A-1/A
g = 3*A/e-e/A
sigma0 = (A-sqrt(A*A-8/e**2))/(2*e)
initial = (8., 0.40539201703575862, 0., 0., 0., 0., 0., 0., 0.)
start, stop = .55, .60


def quantities(row):
    mu, z, Y = row[:3]
    b = sqrt(A*A-mu/e**2)
    L = 2*e*b*b*(A-b)*(4*b-C)
    Lmu = (16*b*b-3*(4*A+C)*b+2*A*C)/e
    density = z**4*Y
    H = sqrt((B+density)**2-1-z*z+mu*z**4)
    x = B+density+H
    return b, L, Lmu, density, H, x


def rate(row, alpha, beta):
    mu, z, Y, age, heat, work, m, r, p = row
    b, L, _, _, H, x = quantities(row)
    N = x/(z*b)
    loss = alpha*L/b
    # First six components are nonlinear histories in source proper time.
    # Last three are variations at fixed wall age, integrated on the baseline.
    return (-loss, -N*H*z, loss/(2*x), N, z*loss/(2*x), N*H*z*Y,
            (r+p/x+beta)/b,
            N*((1-H/x)*p+(z*z-2*mu*z**4)*r/x+L*z**4*m/(2*x)),
            N*(2*z*z*r-4*(x-B)*p))


def evolve(t0, t1, row, eps, steps):
    # Integrate within one constant-control segment. Align the grid to jumps.
    inside = start < (t0+t1)/2 < stop
    alpha = 1-eps if inside else 1.
    beta = 1. if inside and eps == 0 else 0.
    n = max(1, ceil(steps*abs(t1-t0)))
    h = (t1-t0)/n

    def shift(y, k, delta):
        return tuple(v+delta*w for v,w in zip(y,k,strict=True))

    for _ in range(n):
        a = rate(row,alpha,beta)
        b = rate(shift(row,a,h/2),alpha,beta)
        c = rate(shift(row,b,h/2),alpha,beta)
        d = rate(shift(row,c,h),alpha,beta)
        mean = ((i+2*(j+k)+l)/6 for i,j,k,l in zip(a,b,c,d,strict=True))
        row = shift(row, mean, h)
    return row


def observables(u, row, eps):
    mu, z, Y, age, heat, work, m, r, p = row
    b, L, Lmu, density, H, x = quantities(row)
    eta = u-eps*max(0.,min(u,stop)-start)
    sigma = g/(8+(g/sigma0-8)*exp(g*eta))
    assert abs(b-(A-2*e*sigma)) < 3e-12
    assert abs(heat-work-z*Y) < 2e-12
    direct = float(start < u < stop)
    flux = (1-eps*direct)*L*z**5/(2*x*x)
    dlog_flux = -direct+Lmu*m-5*r-2*p/x
    d_density = (H*p-(z*z-2*mu*z**4)*r-L*z**4*m/2)/x
    return dict(u=u, age=age, radius=1/z, flux=flux, density=density, Y=Y,
                dlog_flux=dlog_flux, dlog_density=d_density/density, dlog_radius=r)


def run(steps):
    before = evolve(0.,start,initial,0.,steps)
    answers = {}
    for label in (.575,.65,.70):
        def at_age(eps, target=None):
            crossed = label > stop
            begin = stop if crossed else start
            state = evolve(start,stop,before,eps,steps) if crossed else before
            u = label
            for _ in range(6):
                row = evolve(begin,u,state,eps,steps)
                if target is None or abs(row[3]-target) < 5e-14:
                    return observables(u,row,eps)
                b, _, _, _, _, x = quantities(row)
                u -= (row[3]-target)*b*row[1]/x
                assert u > begin and (crossed or u < stop)
            raise ArithmeticError("Failed to match wall age")

        base = at_age(0.)
        changed = at_age(.5,base['age'])
        assert changed["density"] < base["density"] and changed["Y"] < base["Y"]
        assert (changed["flux"] > base["flux"]) == (label > stop)
        assert changed["radius"] > base["radius"]
        # One-sided differentiation on the admissible side of saturation.
        eps = .001
        one = at_age(eps,base["age"])
        half = at_age(eps/2,base["age"])
        for key in ('flux','density','radius'):
            finite = (4*(half[key]-base[key])-(one[key]-base[key]))/(eps*base[key])
            assert abs(finite-base["dlog_"+key]) < 2e-8
        for key in ('u','age','radius','flux','density','Y'):
            answers[label,"base "+key] = base[key]
            answers[label,"test "+key] = changed[key]
        for key in ('flux','density','radius'):
            answers[label,"variation "+key] = base["dlog_"+key]
            answers[label,"fraction "+key] = changed[key]/base[key]-1
    return answers


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    inequalities()
    coarse, fine = run(2048), run(4096)
    print("label quantity                   estimate      step change")
    for key, value in fine.items():
        error = abs(coarse[key]-value)
        print(f"{key[0]:.3f} {key[1]:<18} {value:19.12g} {error:12.3g}")
        assert error < 1e-9*max(abs(value),1e-3)
