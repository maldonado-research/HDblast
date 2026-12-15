"""Numerical onsets for one outgoing chain. Independent bounds in checks.py."""
import csv
from pathlib import Path
import numpy as np

L = 9.7
GAPS = (0, .01, .02, .05, .15, .25, .5, 1, 2, 5, 10, 20)


def internal(n):
    """The retained chain is B. Occupation order is 00,01,10,11."""
    eye = np.eye
    h = 65/8 * eye(n) + eye(n, k=1) + eye(n, k=-1)
    h[0, 0] = 1/8
    r = 2 * eye(n, 1) @ eye(1, n) - eye(n)
    f = np.kron(h, eye(4)) - np.kron(eye(n), np.diag([0, 1, 1, 2])/8)
    a = f - np.kron(eye(n), eye(4)[[2, 3, 0, 1]])
    b = f + np.kron(r, eye(4)[[1, 0, 3, 2]])
    return a, b, f


def interval(spectrum, length, beta):
    """Diagonal and opposite-face terms and strictly negative Dirichlet count."""
    w, v = spectrum
    k = np.sqrt(20*(w-beta) + 0j)
    diag = (v * (k / np.tanh(k*length)).real) @ v.T
    cross = -(v * (k / np.sinh(k*length)).real) @ v.T
    count = int(np.floor(k.imag * length/np.pi).sum())
    return diag, cross, count


def inertia(spectra, gap, beta):
    a, b, f = spectra
    w, v = f
    outer = (v * np.sqrt(20*(w-beta))) @ v.T
    u, r, neg_a = interval(a, L, beta)
    z, t, neg_b = interval(b, L, beta)
    o = np.zeros_like(z)
    if gap:
        y, s, _ = interval(f, gap, beta)
        form = np.block([[u+outer, r, o, o], [r, u+y, s, o],
                         [o, s, y+z, t], [o, o, t, z+outer]])
    else:
        form = np.block([[u+outer, r, o], [r, u+z, t], [o, t, z+outer]])
    return neg_a + neg_b + np.count_nonzero(np.linalg.eigvalsh(form) < 0)


def onsets(spectra, gap):
    levels = []
    for j in range(1, 7):
        lo, hi = 4.92, 5.02
        for _ in range(45):
            e = (lo + hi)/2
            if inertia(spectra, gap, e - 49/8) < j:
                lo = e
            else:
                hi = e
        levels.append((lo+hi)/2)
    return levels


def table(n):
    spectra = [np.linalg.eigh(v) for v in internal(n)]
    return np.array([[d] + onsets(spectra, d) for d in GAPS])


def main():
    header = 'gap,e1,e2,e3,e4,e5,e6'.split(',')
    filename = Path(__file__).with_name('levels.csv')
    result = table(10)
    if not filename.exists():
        with filename.open('x', newline='') as f:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(header)
            for gap, *row in result:
                writer.writerow([f'{gap:g}'] + [f'{x:.14f}' for x in row])
    with filename.open(newline='') as f:
        reader = csv.reader(f)
        if next(reader) != header:
            raise ValueError('Wrong onset columns')
        expected = np.array(list(reader), dtype=float)
    np.testing.assert_allclose(expected, result, atol=2e-12, rtol=0)
    larger = table(12)
    np.testing.assert_allclose(larger, result, atol=2e-12, rtol=0)
    print('Maximum onset difference between 10 and 12 retained sites',
          f'{np.max(np.abs(larger-result)):.3g}')


if __name__ == '__main__':
    main()
