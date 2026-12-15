"""Check all scalar caps and counts without importing the calculation."""
import csv
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal, solve_triangular
from scipy.special import roots_hermitenorm


def radius(s, k):
    offdiag = np.sqrt(np.maximum(0., s-np.arange(1, k)))
    return eigh_tridiagonal(np.zeros(k), offdiag, eigvals_only=True)[-1]


def transfer(x, k, angle):
    # For an initially empty band the updated shell amplitude is the sum
    # of previous increments along the corresponding bright directions.
    times = x*np.arange(k)/(k-1)
    arg = times[:, None] - times[None, :]
    gram = np.sinc(arg)/np.sinc(arg/k)
    response = solve_triangular(np.eye(k)+(1-np.cos(angle))*np.tril(gram, -1),
                                np.sin(angle)*np.eye(k), lower=True)
    # One column per incident donor. A common phase is immaterial.
    return np.sum(response*(gram @ response))


def exponential_minus_one(z):
    assert 0 < z < 3
    return z + z*z/(2*(1-z/3))


def expansion():
    z, g = F(1, 1000), F(51, 10**8)
    duration = exponential_minus_one(z/2)/(10*g)
    stationary = exponential_minus_one(z)/2
    moving = exponential_minus_one(2*z)/10000
    assert duration < F('98.064')
    assert (stationary*duration/2)**2 < F('0.000602')
    assert (moving*duration/2)**2 < F('9.64e-11')
    print('Rational upper estimates for U and the two squared angles',
          *map(float, (duration, (stationary*duration/2)**2, (moving*duration/2)**2)))


def main():
    expansion()
    for k in (2, 4, 8, 16, 32, 64):
        root = roots_hermitenorm(k)[0][-1]
        assert abs(root-radius(k, k)) < 1e-12
        print('Target, necessary x, ideal designed x', k, root**2/4, (k-1)**2/k)
    with Path(__file__).with_name('delay.csv').open(encoding='utf8', newline='') as fh:
        rows = list(csv.reader(fh))
    assert rows[0] == ['x', 'hermite', 'cap', 'full', 'half', 'weak']
    k = 64
    assert len(rows) == 253+1
    error = 0.
    for n, row in enumerate(rows[1:]):
        x, h, cap, *values = map(float, row)
        assert x == n/4 and 1 <= cap <= h <= k
        assert radius(h-1.01e-8, k) <= 2*np.sqrt(x)+1e-10
        if h < k:
            assert radius(h, k) >= 2*np.sqrt(x)-1e-10
        envelope = min(h, 1+np.pi*x, 1+(np.pi*x)**2)
        assert -1e-11 <= cap-envelope <= 1.1e-8
        g = np.sinc(x/(k-1))/np.sinc(x/(k*(k-1)))
        assert values[0] <= 1+(k-1)*(1-g*g)+1e-9
        if x == 10:
            assert 1+(k-1)*(1-g*g) < 6.051 < values[1]
        answer = [transfer(x, k, np.pi/j) for j in (2, 4, 64)]
        np.testing.assert_allclose(answer, values, atol=1e-9, rtol=0)
        error = max(error, np.max(np.abs(np.subtract(answer, values))))
    print('759 donor responses vs published counts, maximum absolute error', error)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
