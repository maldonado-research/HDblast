"""Rational checks of the sufficient inequalities in focusing.md."""
from fractions import Fraction as Q
from math import sqrt

lower, upper, cut = Q('.123'), Q('.129'), Q('.01')
z2 = Q('1e-52')
slope = Q('.0342')
offset = Q('.034045')
b_max = Q('.11810')


def check():
    # The null chart puts the entire ray above R_a/52. Use
    # arctan(x) >= x - x^3/3 at x = 52/R_a.
    assert 52 - Q(52**3, 3)*z2 > 1 + 1/(2*cut)
    assert 52**2*z2 < cut**2

    # Bound the reciprocal time average with a lower bound for B.
    c_lo, c_hi = Q('.27842'), Q('.27843')
    assert c_lo**2 < cut/upper < c_hi**2
    B = Q('.9473')
    assert B*(1 + lower*(1 + c_hi + c_hi**2)/3) < 1
    X = lower*c_lo
    assert 0 < B*X < 1
    assert 1 - B > B*(2 - B)*X  # denominator increases on [0, X]
    denom = (1 - B*X)*(1 + (2 - B)*X)
    assert X**2/denom > slope**2 + z2

    # Use a <= Z_e (upper*Z_e - slope*sqrt(1-a^2)).
    rough = Q('.095')
    assert upper - rough > 0 and upper < 1
    assert (upper - rough)**2 < slope**2*(1 - rough**2)
    assert offset**2 < slope**2*(1 - rough**2)
    assert upper*c_lo > offset
    cap = upper - offset
    assert (cut + b_max)**2 > (upper**2 + z2)*(1 - b_max**2)

    # Angular launch and comoving energy integrals.
    assert (1 - cap**2)**3 > (1 - Q('.01350'))**2
    integral = Q(3, 4)*cap**2*(2 - cap**2)
    assert integral**2 < Q('.01356')**2*(1 - b_max**2)
    print('Z_e   launch_cosine   launch_share   energy_share')
    for Z in map(Q, ('1', '.9', '.8', '.7', '.6', '.5', '.4', '.3')):
        a = Z*(upper*Z - offset)
        share = 1 - (1 - float(a)**2)**1.5
        energy = .75*float(a)**2*(2 - float(a)**2)/sqrt(1 - b_max**2)
        print(f'{float(Z):.1f}   {float(a):.8f}      {share:.9f}    {energy:.9f}')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
