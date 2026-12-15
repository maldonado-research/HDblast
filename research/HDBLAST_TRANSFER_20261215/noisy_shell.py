"""Exact small-matrix and budget checks for noisy_shell.md. Standard library."""
from fractions import Fraction as F


def projected(n):
    """Verify a Poisson observable for exposure dephasing rate one.

    Occupation order 0,A,B,AB,(d). Return Gershgorin bounds for Q-Q00 I.
    Matrices below are 200 times the real and imaginary parts of Q.
    """
    if n == 4:
        real = [[25, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, -25]]
        imag = [[0, -25, -25, 0], [25, 0, 0, -25], [25, 0, 0, -25],
                [0, 25, 25, 0]]
    else:
        assert n == 5
        real = [[34, 0, 0, 15, 0], [0, 39, -20, 0, 5], [0, -20, 39, 0, 5],
                [15, 0, 0, -31, 0], [0, 5, 5, 0, -81]]
        imag = [[0, -30, -30, 0, -5], [30, 0, 0, -40, 0],
                [30, 0, 0, -40, 0], [0, 40, 40, 0, -40], [5, 0, 0, 40, 0]]
    h = [[0]*n for _ in range(n)]
    for i, j in [(0, 1), (0, 2), (1, 3), (2, 3), (3, 4)]:
        if j < n:
            h[i][j] = h[j][i] = 1

    def comm(matrix, i, j):
        return sum(h[i][k]*matrix[k][j]-matrix[i][k]*h[k][j] for k in range(n))

    counts = [0, 1, 1, 2, 2][:n]
    rows = []
    for i in range(n):
        for j in range(n):
            assert real[i][j] == real[j][i] and imag[i][j] == -imag[j][i]
            rhs = 100*(counts[i]-F(sum(counts), n)) if i == j else 0
            assert -comm(imag, i, j)-(i != j)*real[i][j] == rhs
            assert comm(real, i, j)-(i != j)*imag[i][j] == 0
        center = real[i][i]-real[0][0]
        radius = sum(abs(real[i][j])+abs(imag[i][j]) for j in range(n) if i != j)
        rows.extend([F(center-radius, 200), F(center+radius, 200)])
    return min(rows), max(rows)


def main():
    m, X, nu = 8, 100, 1
    gamma, B, a = F('1e-8'), 7, F('.7')
    # Upper bound B for kappa=sqrt(8) or zero, lower a for 2/sqrt(m).
    assert (B-2)**2 > F(9*8, 4) and m*a*a < 4
    assert 1+(2*F('3.14')*F(3, 8))**2 > F(5, 2)**2  # 2E>7
    assert 1+4*F(22, 7)**2*F(7, 2)**2 < 23**2 and 4*23 < 14*7
    lower, upper = projected(5)[0], projected(4)[1]
    assert lower == -1 and upper == F(1, 4)
    gain = F(1, 10)+(lower-upper)/X
    assert gain == F('.0875')

    C = gamma*m*m*B/6
    mean = C*(2+3*X*B/(2*a)+F(3, 2)*nu*X)
    square = mean**2+F(5, 2)*nu*X*C*C
    assert mean < F('.001234') and square < F('.000001522')
    floor = gain-2*mean-14*square
    assert floor > F('.085')
    work = 2*mean*gamma*B*(2+F(3, 4)*nu*X)/7
    assert work < F('1.9e-9')
    print("projected lower, mean error, mean square, full lower, energy cost cap")
    print(*(f'{float(v):.12g}' for v in (gain, mean, square, floor, work)))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
