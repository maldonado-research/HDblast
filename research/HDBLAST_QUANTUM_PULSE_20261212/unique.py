"""Exact derivative inequalities for the Sauter uniqueness proof in unique.md."""
from fractions import Fraction as Q
from math import factorial
import json


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def prove():
    t, mu = 18, Q(".287")
    z_max, left, right = Q(".5"), Q(".1"), Q(".2")
    pi_lo, pi_hi = Q(3), Q("3.1415927")
    d = 1 - z_max**2

    need(mu**2 / (2*d) < left, "rectangle above the moving endpoint")
    # Each frozen correction factor is at least 1 - exp(-pi*T1^2).
    correction = Q(".99")
    need((1 - 1/(1+pi_lo*t*t))**2 > correction, "frozen correction")
    # Taylor's theorem through odd order bounds exp(-x) from below.
    weight = Q(".25")
    x = 2*pi_hi*right
    need(sum((-x)**j / factorial(j) for j in range(6)) > weight,
         "exponential on the rectangle")
    positive = 2*t*d*z_max*(right-left)*weight*correction

    def moment(j):
        return Q(factorial(j), 6**(j+1))

    def supremum(j):
        return Q(factorial(j), 6**j)

    interior = 6*moment(2)/t**3 + 4*moment(3)/t**5
    edge = (supremum(2)/t + 3*supremum(3)/t**3
            + 3*supremum(4)/t**5 + supremum(5)/t**7)
    need(positive > Q(".33"), "positive contribution")
    need(interior < Q(".00001") and edge < Q(".0032"), "negative contributions")
    need(positive-interior-edge > Q(".33"), "positive derivative")
    return dict(T_at_least=t, positive_term_lower=float(positive),
                interior_loss_upper=float(interior), edge_loss_upper=float(edge),
                derivative_before_prefactor_above=.33)


if __name__ == "__main__":
    print(json.dumps(prove(), indent=2, allow_nan=False))
