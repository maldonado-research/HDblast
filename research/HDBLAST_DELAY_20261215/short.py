"""Four-mode passive check for short.md. NumPy only."""
import math

import numpy as np


def envelope(d, s):
    """Upper bound on the normalized occupation perpendicular to the contact."""
    if d == 0:
        return 0.0
    if s <= math.pi / 4:
        return math.sin(s)**2
    if s <= d - 1 + math.pi / 4:
        return s + 0.5 - math.pi / 4
    if s <= d - 1 + math.pi / 2:
        return d - math.sin(d - 1 + math.pi / 2 - s)**2
    return float(d)


def evolution(generator):
    values, vectors = np.linalg.eigh(generator)
    return (vectors * np.exp(-1j * values)) @ vectors.conj().T


def mean(omega, time, width):
    """Two matched modes followed by two independent donor modes."""
    wait = min(time, math.pi / (2 * omega))
    assert 0 <= 2 * width < wait
    free = np.diag([-omega, omega, 0.0, 0.0])
    u = np.array([1., 1., 0., 0.]) / math.sqrt(2)

    def pulse(j):
        donor = np.eye(4)[j]
        contact = np.outer(donor, u) + np.outer(u, donor)
        return evolution(width * free + (math.pi / 2) * contact)

    # Initial free evolution leaves the input covariance unchanged.
    total = pulse(3) @ evolution((wait - 2 * width) * free) @ pulse(2)
    np.testing.assert_allclose(total.conj().T @ total, np.eye(4), atol=1e-13, rtol=0)
    return float(np.sum(np.abs(total[:2, 2:])**2))


def main():
    tol = 1e-12
    print("omega*T, upper bound, swap limit, finite-pulse means (decreasing widths)")
    for fraction in [1/12, 1/4, 1/3, 1/2, 2/3, 1]:
        s = fraction * math.pi
        upper = 1 + envelope(1, s)
        for omega in [0.5, 1., 3.]:
            time = s / omega
            ideal = mean(omega, time, 0.)
            assert abs(ideal - upper) < tol
            results = []
            for resolution in [128, 1024, 8192]:
                width = 1 / (resolution * omega)
                actual = mean(omega, time, width)
                assert -tol <= upper - actual <= 16 * omega * width + tol
                results.append(actual)
            if omega == 1.:
                print(*(f"{v:.10f}" for v in [s, upper, ideal, *results]))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
