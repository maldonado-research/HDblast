"""Leading response to a local change of emission power at the first return.

The radial checks use exact arithmetic. The numerical example integrates
the background separately and uses the earlier first-light and return
labels. Default mode uses only the Python standard library.
"""
from fractions import Fraction as Q
from math import exp, factorial, sqrt


def radial(e, A, b, t, ell):
    """Substitute the proposed fields and radial derivatives at R = e t².

    All fields are coefficients of f T_(m+1), except G which enters the
    metric at the following order. A and e form a rational right triangle.
    """
    assert A*A == 1+e*e and 0 < b <= A and t >= 1
    c = A/e
    sig = (A-b)/(2*e)
    mu = e*e*(A*A-b*b)
    R = e*t*t
    x = (R-e)/b
    p = b/R
    mass = mu/R**4
    bl = -(1+R*R-mu/R**2)/(b*R)
    blx = (1/R**2-1-3*mass)
    L = ell*(ell+2)
    lam, D = L/R**2, (L-3)/R**2

    # Affine metric and optical data before the new returning ray.
    psi = -3*p*x/2
    db = -3*e*b/(2*R**2)
    zeta = -3*e/(2*R)
    zx_connection = -p*zeta
    shift = 3*x*(1+b*x/(2*e))
    shiftx = 3*(1+b*x/e)
    V = 3*x/(2*e*R)
    Vx = 3/(2*R**2)
    beta = -3*x
    assert db == p*zeta
    assert zx_connection+3*p*zeta == 2*db
    assert shiftx == 2*p*shift-2*zeta
    assert Vx+3*p*V/2 == (shiftx+p*shift+psi)/(2*R**2)
    assert beta == 2*(R*R*V-shift)
    assert V+(3*x/2-shift)/R**2 == 0

    # Independently substitute the radial profiles into the opposite
    # optical trace and the null curvature transport equation.
    vbar = 16*sig*(e/R)**3+8*mass*beta
    vbarx = -48*p*sig*(e/R)**3+8*mass*(-3-4*p*beta)
    dbl = -vbar/4-D*beta/3-bl*zeta
    dblx = -vbarx/4+D*(3+2*p*beta)/3-blx*zeta-bl*zx_connection
    z = -24*sig*e/(5*b)*(t-t**-4)
    zx = -12*sig/(5*t)*(1+4*t**-5)
    assert dblx+3*(p*dbl+bl*db) == -4*D*psi/3-2*lam*zeta/3
    assert zx == p*z/2-3*vbar/4+6*mass*beta
    if t == 1:
        assert dbl == -c-2*sig-b/(2*e)
        assert db == -c+2*sig-b/(2*e)
        assert z == shift == psi == V == 0


def exact_checks():
    count = 0
    for e, A in [(Q(3, 4), Q(5, 4)), (Q(15, 8), Q(17, 8))]:
        for f in (Q(1, 2), Q(4, 5), Q(1)):
            for t in (Q(1), Q(13, 11), Q(3, 2), Q(7, 3)):
                for ell in (2, 3, 9):
                    radial(e, A, f*A, t, ell)
                    count += 1
    print(count, "exact radial cases passed")


E = 1.8
A = sqrt(1+E*E)
B = 9/8
G = 3*A/E-E/A
SIG0 = (A-sqrt(A*A-8/E**2))/(2*E)
R1 = 2.4667481301482868
RETURN = 0.50490940702548449


def source(u):
    sig = G/(8+(G/SIG0-8)*exp(G*u))
    b = A-2*E*sig
    return sig, G-8*sig, b, E*E*(A*A-b*b)


def background(n):
    """Follow the wall and the first returning ray from first reception."""
    def rhs(u, state):
        z, y, ray, log_compression = state
        sig, j, b, mu = source(u)
        density = y*z**4
        J = sqrt((B+density)**2-1-z*z+mu*z**4)
        K = J+B+density
        return (-K*J/b, 2*E**3*b*sig*j/K,
                -(1+ray**2-mu/ray**2)/(2*b),
                (ray+mu/ray**3+2*E*sig*j)/b)

    h = RETURN/n
    state = (1/R1, 0., R1, 0.)
    for i in range(n):
        def step(d, frac):
            return tuple(x+h*frac*y for x, y in zip(state, d))
        t = i*h
        a = rhs(t, state)
        b = rhs(t+h/2, step(a, 0.5))
        c = rhs(t+h/2, step(b, 0.5))
        d = rhs(t+h, step(c, 1.))
        state = step([i+2*j+2*k+l for i,j,k,l in zip(a,b,c,d)], 1/6)

    z, y, ray, log_compression = state
    return 1/z, y*z**4, ray, exp(log_compression)


def clock(r, density, u):
    sig, j, b, mu = source(u)
    J = sqrt((B+density)**2-1-1/r**2+mu/r**4)
    return b/(r*(B+density+J))


def benchmark():
    low = background(512)
    high = background(1024)
    assert max(abs(a-b) for a,b in zip(low,high)) < 5e-11
    r, density, ray, compression = high
    assert abs(ray-E) < 2e-12
    sig, j, b, mu = source(RETURN)
    chi = clock(r, density, RETURN)
    chi1 = clock(R1, 0., 0.)
    beta = chi1*compression

    def amplitude(R, b):
        return -24*E/(5*b)*sqrt(R/E)*(1-(E/R)**2.5)

    # First-reply normalization at ell=2 and unit launch drive.
    L, m = 8, 5
    initial_slope = amplitude(R1, source(0.)[2])*SIG0*chi1**3
    B2 = -sqrt(E/R1)*beta**3*initial_slope/4
    C2 = 2*L*(L-3)*B2/(3*E**4)
    power = 2*sig*(j-8*sig)*C2
    q = power*(E/r)**3*chi**(m+2)
    tide = amplitude(r,b)*power*chi**(m+3)
    C = q+density*tide
    X = (r-E)/b
    f = power/sig
    area = 6*sig*(E/r)**3+3*L*X/(2*E*r)-3*A/E
    print("r, density, chi, separation ratio",r,density,chi,compression)
    print("power, one-face flux q, incident tide, C",power,q,tide,C)
    print("coefficients in receiver proper time, factorial basis")
    terms = {
        'source': (m, f*chi**m/j),
        'redshift': (m+1, -2*f*chi**(m+1)),
        'sample': (m+2, (j-8*sig)*f*chi**(m+2)),
        'beam': (m+2, area*f*chi**(m+2)),
        'flux': (m, 2*q),
        'dgeo': (m+1, 2*q),
        'R4geo': (m, -12*q),
        'E4': (m+1, tide/4),
        'Pgeo': (m+2, -2*q),
        'Mgeo': (m+2, -2*q),
        'Pi': (m+3, 4*C/5),
    }
    for key,(degree,coeff) in terms.items():
        print(key,degree,coeff)
    return terms


def compare(terms):
    """Compare predicted leading terms with the metric solution (NumPy)."""
    from pathlib import Path
    import runpy
    solve = runpy.run_path(str(Path(__file__).with_name('receive.py')))['solve']
    print("nodes, emitter interval, ratios of direct response to leading terms")
    for t in (0.005, 0.0025, 0.00125):
        ratios = []
        for n in (23, 31):
            _, values = solve(n=n, end=RETURN+t, gamma=0.)
            s = values['tau'][-1]-values['tau'][0]
            row = [float(values[k][-1])*factorial(m)/(s**m*coef)
                   for k,(m,coef) in terms.items()]
            print(n,t,*(f'{k} {v:.7g}' for k,v in zip(terms,row)))
            ratios.append(row)
            assert max(abs(r-1) for r in row) < 32*t
        error = max(abs(a-b) for a,b in zip(*ratios))
        print("largest change",error)
        assert error < 0.0003


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare', action='store_true', help='also run receive.py with NumPy')
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    exact_checks()
    terms = benchmark()
    if args.compare:
        compare(terms)
