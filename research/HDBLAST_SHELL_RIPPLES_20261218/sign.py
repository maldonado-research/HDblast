"""Exact polynomial signs for the quadrupole comparison in sign.md.

Run python3 -I -B sign.py. Only the Python standard library is used.
"""
from fractions import Fraction as F

Y0 = F(81, 25)                 # (9/5)^2
L = 8


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def polynomials(w, P):
    """Denominator-cleared differences, evaluated with rational inputs."""
    y = Y0+w
    D = y*y+y-8
    M = (1+3*P)*y*y+8
    N = D+P*y*y
    F1 = N/D
    gamma = 32/M
    J = (16-y)/D

    def flow(u):
        return L*y/D-6*gamma+(2+2*gamma)*u-F1*u*u

    low = F(19, 10)-2/y
    high = F(17, 8)+F(14, 5)/y
    # Inward log-radius derivatives: low'=-4/y, high'=28/(5y).
    lower = F1*flow(low/F1)+2*J*(F1-1)*low/F1+4/y
    upper = F(28, 5)/y-flow(high)
    return lower*y*y*D*D*M*N, upper*y*y*D*M


def coefficients(values):
    """Recover ordinary polynomial coefficients from values at 0,1,...,d.

    The j-th forward difference multiplies the polynomial binomial(x,j).
    """
    values = list(values)
    result = [F(0)]*len(values)
    basis = [F(1)]
    while values:
        for k, x in enumerate(basis):
            result[k] += values[0]*x
        j = len(basis)
        basis = [(a-(j-1)*b)/j for a,b in zip([0]+basis,basis+[0])]
        values = [b-a for a,b in zip(values,values[1:])]
    return result


def verify(index, degree_w, degree_p):
    # Polynomials of degrees at most degree_w, degree_p are determined
    # exactly on this tensor grid. Positivity is tested on the coefficients.
    rows = [coefficients(polynomials(i,j)[index] for i in range(degree_w+1))
            for j in range(degree_p+1)]
    matrix = [coefficients(column) for column in zip(*rows)]
    check(matrix[0][0] > 0, 'constant term')
    check(all(c >= 0 for row in matrix for c in row), 'negative coefficient')
    # Reconstruction away from the interpolation nodes as a regression test.
    w, P = F(7, 11), F(11, 13)
    value = sum(c*w**i*P**j for i,row in enumerate(matrix)
                for j,c in enumerate(row))
    check(value == polynomials(w,P)[index], 'reconstruction')
    return sum(c > 0 for row in matrix for c in row)


def main():
    check(Y0*Y0+Y0-8 > 0, 'exterior factor')
    check(0 < F(19,10)-2/Y0 < F(19,10) < 2, 'lower boundary')
    check(2 < F(17,8) < F(17,8)+F(14,5)/Y0 < 3, 'upper boundary')
    print('Positive lower comparison coefficients', verify(0,10,3))
    print('Positive upper comparison coefficients', verify(1,6,2))
    print('Both comparisons are strict for r >= 9/5 and P >= 0.')


if __name__ == '__main__':
    main()
