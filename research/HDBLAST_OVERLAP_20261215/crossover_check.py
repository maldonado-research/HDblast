"""Independent two-state crossover check. Run python3 -I -B crossover_check.py.

Evolve the complex amplitude U and an independent scalar V via a four-stage
(order eight for regular solutions) implicit Gauss-Legendre collocation in
y = x**(1/4), with x = gamma*t. No real-component density-matrix ODE solver.
The Fermi factors underflow for these temperatures. The common rest-energy
phase drops out of F = U U^dagger. Use V from integrated power in the rates,
then compare V + tr(hF) with 2. Numerical checks are not error certificates.
"""
from pathlib import Path
import csv
from math import cosh, exp, hypot, sin, sinh, sqrt, tanh
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss

D, GAMMA = 1e-6, 1e-3
H1, H2 = 1-D/2, 1+D/2
EPS = D/(2*GAMMA)
RATIOS = (0., .01, .1, .25, .5, 1., 2., 4., 10., 100., 1000.)


def gauss_table():
    nodes, weights = leggauss(4)
    nodes = [(float(t)+1)/2 for t in nodes]
    weights = [float(w)/2 for w in weights]
    basis = []
    for i, t in enumerate(nodes):
        p = Polynomial([1.])
        for j, z in enumerate(nodes):
            if i != j:
                p *= Polynomial([-z, 1.])/(t-z)
        basis.append(p.integ())
    a = [[float(p(t)) for p in basis] for t in nodes]
    for row, t in zip(a+[weights], nodes+[1.]):
        for k in range(4):
            assert abs(sum(u*z**k for u,z in zip(row,nodes))-t**(k+1)/(k+1)) < 5e-15
    return nodes, weights, a


C, W, A = gauss_table()


def populations(state):
    a,b,c,e,_ = state
    n1 = abs(a)**2+abs(b)**2
    n2 = abs(c)**2+abs(e)**2
    z = a*c.conjugate()+b*e.conjugate()
    return n1, n2, z


def flux(state, ratio):
    a,b,c,e,v = state
    assert 0 <= v <= 2
    tau = ratio * sqrt(sqrt(v/2)) if ratio is not None else None  # T / d
    r = .5 if tau is None else (1/(1+exp(-.5/tau)) if tau else 1.)
    s = 1-r
    n1,n2,z = populations(state)
    power = H1*n1 + H2*n2 + 2*(H1*r+H2*s)*z.real
    return ((-.5+1j*EPS)*a-r*c, (-.5+1j*EPS)*b-r*e,
            (-.5-1j*EPS)*c-s*a, (-.5-1j*EPS)*e-s*b, power)


def advance(state, rate, y, step):
    # Stage weights already include the Jacobian dx/dy = 4 y^3.
    jac = [4*step*(y+t*step)**3 for t in C]
    def update(coeff, slopes):
        w,x,u,v = (z*d for z,d in zip(coeff,jac))
        k,l,m,n = slopes
        return tuple(a + (w*b+x*c+u*e+v*f)
                     for a,b,c,e,f in zip(state,k,l,m,n))
    slopes = [flux(state,rate)]*4
    for _ in range(40):
        stages = [update(row,slopes) for row in A]
        new = [flux(z,rate) for z in stages]
        if max(abs(u-v) for a,b in zip(new,slopes) for u,v in zip(a,b)) <= 2e-15:
            return update(W,new)
        slopes = new
    raise RuntimeError("Stage iteration failed to converge")


def solve(ratio, n):
    h = 5**.25/n
    state = (1+0j,0j,0j,1+0j,0.)
    balance = determinant = excess = 0.
    min_power = 2.
    for i in range(n):
        before = state[-1]
        state = advance(state,ratio,i*h,h)
        a,b,c,e,v = state
        n1,n2,z = populations(state)
        mean = (n1+n2)/2
        high = mean+hypot((n1-n2)/2,abs(z))
        low = abs(a*e-b*c)**2/high
        assert 0 < low <= high and v >= before
        # det(F) = exp(-2x) and contraction give both trace bounds.
        x = ((i+1)*h)**4
        assert exp(-x)-1e-13 <= mean <= (1+exp(-2*x))/2+1e-13
        balance = max(balance, abs(v+H1*n1+H2*n2-2))
        determinant = max(determinant, abs(a*e-b*c-exp(-((i+1)*h)**4)))
        excess = max(excess, high-1)
        min_power = min(min_power,flux(state,ratio)[-1])
    return mean, v, balance, determinant, excess, min_power


def control_checks():
    x, w = 5., 2*EPS
    # Triangular L and symmetric L give constant generators. The latter is
    # a mathematical control, not a large-temperature approximation to f.
    zero = exp(-x)*(1+2*(sin(w*x/2)/w)**2)
    z = sqrt(1-w*w)
    symmetric = exp(-x)*(cosh(z*x/2)**2+(1+w*w)*(sinh(z*x/2)/z)**2)
    assert abs(solve(0.,128)[0]-zero) < 5e-14
    assert abs(solve(None,128)[0]-symmetric) < 5e-14
    # For 0 < T <= 1000*d, b=L12-1/2 has its minimum at 1000*d.
    # The determinant of hL+L†h increases with b in this range. Its
    # diagonal entries are positive, giving V' >= 0 for F >= 0.
    b = .5*tanh(1/(4*max(RATIOS)))
    det_min = 2*D*b-D**2*(b*b+.25)
    assert det_min > 2.49749e-10
    assert exp(-H1/(max(RATIOS)*D)) == 0
    print("Cold, symmetric, minimum power determinant",zero,symmetric,det_min)


if __name__ == "__main__":
    control_checks()
    print("theta/d           trF/2                V         change    balance    det_err   F_above_1    min_power")
    with Path(__file__).with_name("crossover.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    for ratio, row in zip(RATIOS, rows, strict=True):
        assert float(row["temperature_scale_over_gap"]) == ratio
        coarse = solve(ratio,64)
        fine = solve(ratio,128)
        assert abs(fine[0]-float(row["surviving_fraction"])) < 2e-9
        assert abs(fine[1]/2-float(row["bath_energy_fraction"])) < 2e-9
        delta = abs(fine[0]-coarse[0])
        print(f"{ratio:7g} {fine[0]:.15f} {fine[1]:.15f} {delta:.2e}",
              *(f"{x:.2e}" for x in fine[2:]),flush=True)
        assert delta < 5e-12 and max(fine[2:5]) < 5e-12 and fine[-1] > 0
