"""Domain wall on a uniform chain. Frequencies centered, z=2*b*T."""
import numpy as np
from scipy.fft import dst
from scipy.special import jv


def exact(z):
    a, b = jv([0, 1], z)
    return (z*z*(a*a+b*b)-z*a*b)/2


def finite(z, length):
    # Odd extension of a path diagonalizes the open-chain propagator.
    k = np.pi*np.arange(1, 2*length+1)/(2*length+1)
    init = np.eye(2*length, length)
    def sine(v):
        return dst(v, type=1, axis=0, norm='ortho')
    evolved = sine(np.exp(-1j*z*np.cos(k))[:, None]*sine(init))
    return np.linalg.norm(evolved[length:])**2


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print('z, x, infinite sum, closed form, finite path')
    for z in (0., 0.1, 1., 5., 10., 32., 64., 128.):
        m = int(3*z)+32
        r = np.arange(1, m+1)
        summed = np.sum(r*jv(r, z)**2)
        count = finite(z, m)
        expected = exact(z)
        np.testing.assert_allclose([summed, count], expected, atol=5e-11, rtol=0)
        print(z, z/np.pi, summed, expected, count)
