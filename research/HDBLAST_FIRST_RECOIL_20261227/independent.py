"""Independent differential and spectral checks. SymPy, SciPy, NumPy."""
import numpy as np
import sympy as s
from scipy.linalg import eigh_tridiagonal
from scipy.integrate import quad

if not __debug__:
    raise SystemExit("Enable assertions")


def balance():
    # Real mode. Eliminate the field acceleration via the wave equation.
    r, t, l = s.symbols('r t l', positive=True)
    N, b, p = (s.Function(v)(r, t) for v in ('N', 'b', 'p'))
    v, z = p.diff(t)/N, b*p.diff(r)
    rho = (v**2+z**2+l*p**2/r**2)/2
    wave = (v/b).diff(t)-(r**3*N*z).diff(r)/r**3+N*l*p/(b*r**2)
    rem = (rho/b).diff(t)-(r**3*N*v*z).diff(r)/r**3
    rhs = N.diff(r)*v*z + b.diff(t)/b**2*(v**2+z**2-rho)
    assert s.simplify(rem-rhs-v*wave) == 0
    # Sum one representative mode, imposing the total Einstein constraints.
    # Test the different mass-weighted identity including metric response.
    residual = b*rhs + b.diff(t)*rho/b - b.diff(r)*N*v*z
    residual = residual.subs(N.diff(r), N*(b.diff(r)/b+2*r*(v**2+z**2)/b**2))
    assert s.simplify(residual.subs(b.diff(t), -2*r*N*v*z)) == 0
    print('Proper-volume energy and mass-weighted cancellations passed')


def spectral():
    # Piecewise constant velocities. Primitive is linear between nodes,
    # hence its integrated squared norm has exact consistent mass matrix.
    # Alternatively take the Rayleigh quotient with trapezoid mass and
    # subtract h^2/6 times the stiffness. First value pinned, last free.
    errors = []
    for m in (16, 32, 64, 128):
        h = 1/m
        off = -np.ones(m-1)
        off[-1] *= np.sqrt(2)  # last node has only half weight
        lam = eigh_tridiagonal(np.full(m, 2.), off, eigvals_only=True,
                               select='i', select_range=(0, 0))[0]/h**2
        ratio = 1/lam-h**2/6
        errors.append(4/np.pi**2-ratio)
    assert all(3.98 < x/y < 4.02 for x, y in zip(errors, errors[1:]))
    print("Squared integration norm errors", list(map(float, errors)))
    e = 1.8
    A = np.hypot(1, e)
    sig = (A-np.sqrt(A**2-8/e**2))/(2*e)
    f = 1.01*sig*(3*A/e-e/A-8*sig)/(800*(sig/.10278215)**2.5)
    def integrand(u):
        q = 1e-8+f*(u+(np.cbrt(u)+1-np.cbrt(1-u))/8)
        return 1-np.sqrt(1-q**(2/3))
    d = quad(integrand, 0, 1, epsabs=1e-13, epsrel=1e-11, limit=300)[0]
    assert .000438 < d < .0005
    print("Initial deficit by quadrature", d)


balance()
spectral()
