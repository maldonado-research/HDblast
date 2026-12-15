"""Exact rational estimates for the autonomous finite-time clock comparison."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


def main():
    # reservoir.py checks the reference packet's elementary constants,
    # signs, derivative, yield and work fluctuation inequalities.
    study = Path(__file__).resolve().parent
    run_path(str(study/'reservoir.py'))['certify']()
    pi = F('3.14160')
    g, K = F('.015'), 8
    u, T = F('98.064'), F(491)
    assert 5*u < T
    v, d, alpha = F('.001223'), F('.0274'), F('.061')
    assert g*F('.0815') < v and v*u/2 < alpha
    M, m1, m2 = d+v, v*pi/98, 2*v*(pi/98)**2
    b1 = d*alpha+v
    b2 = M*b1+m1
    b3 = M*b2+2*m1*b1+m2
    c1, c2, c3 = F('.010753'), F('.00019270'), F('.000004424')
    for j, val in enumerate([c1, c2, c3], 1):
        assert (pi/392)**(2*j)*(9+3**(2*j))/10 < val**2
    assert K*K+c1*c1 < F('8.000008')**2
    coef = 8*T/(27*K**2)
    eps, free = F('.00004'), F('.000011')
    assert coef*(c3+3*c2*b1+3*c1*b2+b3) < eps
    assert coef*c3 < free
    err = d*(2*alpha+eps)*eps + v*eps**2
    assert err < F('1.34e-7')
    factor = (g*49)**2/(2*pi)
    assert factor*F('.000005')-err > F('2.9e-7')
    assert -factor*F('.000010')+err < -F('7.2e-7')
    assert v*eps**2 < F('2e-12')
    # T bounds the time and the maximum spatial coordinate in the packet.
    z0, z1, z2, z3 = map(F, ['30', '.92', '.031', '.0012'])
    assert T*alpha < z0
    assert M*z0+alpha < z1
    assert M*z1+m1*z0+b1 < z2
    assert M*z2+2*m1*z1+m2*z0+b2 < z3
    eta = F('.027')
    assert T*eps+coef*(c3*z0+3*c2*z1+3*c1*z2+z3) < eta
    slope_err = (2*d*(eta*(alpha+eps)+z0*eps) +
                 2*alpha*eps+eps**2+2*v*eps*eta)
    assert slope_err < F('.000161')
    assert -factor*F('.012') + slope_err < -F('.00086')
    assert err/(factor*F('.012')) < F('.00013')
    exposure = g*g*3*98/8
    y = 98*F('.75')*F('.9998')*F('.0275')/(3*pi)
    assert exposure*y > F('.04210')**2
    assert (F('.04210')-eps)**2 > F('.00176')
    assert y > F('.463')**2 and exposure > F('.0909')**2
    assert (F('.463')-eps/F('.0909'))**2 > F('.213')
    # Component of the pair sector with a clock orthogonal to its free state.
    low = F('.0076')*392/8
    assert low > F('.37') and F('.015601')*2*u < F('3.14159')
    angle = F('.37')
    decay = angle**2/2-angle**4/24
    assert 2*F('.075')**2*decay > F('.00075')
    prob = factor*F('.75')*F('.9998')*F('.005')
    assert prob > F('.00032')
    assert prob*F('.00075') > F('.000489')**2
    assert (F('.000489')-eps-2*free)**2 > F('1.8e-7')
    # Conservation of the mean does not imply a return in variance.
    assert c3+3*c2*b1+3*c1*b2+b3 < F('.000017')
    second = c2 + 2*c1*d*alpha + d*d*alpha
    assert second < F('.000275')
    debit = 2*K*2*F(5**5, 6**6*K**5)*F('.000017')**2
    assert debit < F('2e-14')
    increase = exposure*y*F('.0000174')-debit-2*eps*second
    assert increase > F('8e-9')
    print("Conditional on unchanged mean, clock variance gain exceeds", float(increase))
    print("Clock mean loss error and slope error ceilings", float(err), float(slope_err))
    print("Unique balancing gap on bracket. Downstream probability > 0.00176.")
    print("Probability of a low-gap pair with changed clock > 1.8e-7.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
