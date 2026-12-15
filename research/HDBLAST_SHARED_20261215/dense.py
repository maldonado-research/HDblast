"""Independent floating check of exchange.py using dense matrix powers.

Run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -I -B dense.py.
This checks the ordered reference numerically. The integer calculation in
exchange.py supplies the bounds including truncation and clock allowances.
"""
from math import comb

import numpy as np


H = 500  # labels in each half
N = 2 * H
M = 270  # truncate the check at this count, without renormalizing
STEPS = np.array([0, 500, 1000, 1015, 1016, 1017, 1018, 2000])


def production():
    """Power the one-encounter matrix, with rows indexing starting counts."""
    m = np.arange(M + 1)
    r = np.sin(np.pi * np.sqrt(m + 1) / 64) ** 2
    step = np.diag(1 - r) + np.diag(r[:-1], 1)
    quarter = np.linalg.matrix_power(step, N // 4)
    half = np.linalg.matrix_power(step, H)
    joint = half[0, :, None] * half
    pk = half[0] @ half
    assert abs(pk.sum() - 1) < 1e-12
    np.testing.assert_allclose(joint.sum(axis=0), pk, atol=1e-14, rtol=0)

    # E[count after j quarters / final count], with zero assigned at K=0.
    fractions = []
    for j in range(1, 5):
        before = np.linalg.matrix_power(quarter, j)[0]
        after = np.linalg.matrix_power(quarter, 4 - j)
        weighted = (before * m) @ after
        fractions.append((weighted[1:] / m[1:]).sum())
    f1, f2, f3, f4 = fractions
    assert abs(f4 - (1 - pk[0])) < 1e-12
    assert abs(f4 / 2 - f2 - 0.243971298049) < 1e-11
    return joint, pk, (f2 - f1) + (f4 - f3) - f4 / 2


def swap_powers(k, start):
    """Binary powering of the random cross-half swap kernel at fixed K."""
    i = np.arange(k + 1)
    j = k - i
    same = i * j + (H - i) * (H - j)
    plus = (H - i) * j
    minus = i * (H - j)
    kernel = (np.diag(same) + np.diag(plus[:-1], 1)
              + np.diag(minus[1:], -1)) / H**2
    h = np.array([comb(H, a) * comb(H, k - a) / comb(N, k)
                  for a in range(k + 1)])
    np.testing.assert_allclose(h @ kernel, h, atol=1e-14, rtol=0)
    assert abs(h @ np.sign(k - 2 * i)) < 1e-14
    rows = np.tile(start, (len(STEPS), 1))
    remaining = STEPS.copy()
    while remaining.any():
        odd = remaining % 2 == 1
        rows[odd] = rows[odd] @ kernel
        remaining //= 2
        if remaining.any():
            kernel = kernel @ kernel
    return rows, h


def main():
    joint, pk, gap = production()
    lower = np.zeros(len(STEPS))
    upper = np.zeros(len(STEPS))
    for k, probability in enumerate(pk):
        rows, h = swap_powers(k, joint[:k+1, k])
        assert np.max(np.abs(rows.sum(axis=1) - probability)) < 1e-12
        lower += rows @ (0.5 * np.sign(k - 2 * np.arange(k + 1)))
        upper += 0.5 * np.abs(rows - probability * h).sum(axis=1)
    quarters = gap * (1 - 1 / H) ** STEPS
    # Columns give the median-score gap, same-K TV, and quarter-score gap.
    observed = np.column_stack((lower, upper, quarters))
    expected = [
        [0.3816789374616, 0.5280695074229, 0.1320562871198],
        [0.0782288335285, 0.0796754715940, 0.0485321717912],
        [0.0106697578633, 0.0106946008827, 0.0178361193559],
        [0.0100474392424, 0.0100694658666, 0.0173084624097],
        [0.0100072649595, 0.0100291155970, 0.0172738454849],
        [0.0099672511884, 0.0099889272449, 0.0172392977939],
        [0.0099273972893, 0.0099489001593, 0.0172048191984],
        [0.0001939043619, 0.0001939124999, 0.0024090269431],
    ]
    np.testing.assert_allclose(observed, expected, atol=1e-11, rtol=0)
    assert lower[STEPS == 1016].item() > .01 > upper[STEPS == 1017].item()
    assert quarters[STEPS == 1017].item() > .0172
    print("Swaps, median gap, same-K TV, quarter gap")
    for t, row in zip(STEPS, observed):
        print(t, *(f"{value:.12f}" for value in row))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
