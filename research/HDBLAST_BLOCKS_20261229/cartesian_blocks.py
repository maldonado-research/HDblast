"""Independent Cartesian checks on the 14-oscillator exchange, N <= 8."""
import csv
from itertools import combinations, combinations_with_replacement
from math import ceil, comb, cos, factorial, fsum, prod, sin, sqrt
from pathlib import Path
import sys

root = Path(__file__).resolve().parent
indices = tuple(combinations(range(4), 2))


def tensors():
    # First six tensors have one symmetric pair of off-diagonal entries.
    out = [(5 + k, i + 1, j + 1, sqrt(2.0)) for k, (i, j) in enumerate(indices)]
    # The last three are the traceless rows of a normalized Hadamard matrix.
    diag = ((1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))
    if '--rotated' in sys.argv:
        u, v, w = diag
        diag = [tuple((3*a + 4*b)/5 for a, b in zip(u, v)),
                tuple((3*b - 4*a)/5 for a, b in zip(u, v)), w]
    for k, row in enumerate(diag):
        assert abs(sum(row)) < 1e-14
        for j, other in enumerate(diag):
            assert abs(sum(a*b for a, b in zip(row, other)) - 4*(j == k)) < 1e-14
        out.extend((11+k, j, j, c/2) for j, c in enumerate(row, 1))
    return out


def cartesian(N):
    # Under coordinate reflection i, b_i and incident off-diagonal c's flip.
    signs = (0, 1, 2, 4, 8, *((1 << i) | (1 << j) for i, j in indices), 0, 0, 0)
    groups = {e: [] for e in range(N, 3*N+1, 2)}
    for modes in combinations_with_replacement(range(14), N):
        mask = 0
        for i in modes:
            mask ^= signs[i]
        if mask == 0:
            n = tuple(modes.count(i) for i in range(14))
            E = n[0] + 2*sum(n[1:5]) + 3*sum(n[5:])
            groups[E].append(n)
    return groups


def transitions(states):
    where = {n: k for k, n in enumerate(states)}
    edges = []
    sums = [0.]*len(states)
    ops = tensors()
    for k, n in enumerate(states):
        for c, b, d, t in ops:
            r = n[b]*(n[d] - (d == b))
            if not r:
                continue
            y = list(n)
            y[b] -= 1
            y[d] -= 1
            y[c] += 1
            y[0] += 1
            l = where[tuple(y)]
            value = t*sqrt(r*y[c]*y[0])
            # Real skew generator in the gauge psi_odd = -i x_odd.
            edges.append((l, k, value) if n[0] % 2 else (k, l, value))
            sums[k] += abs(value)
            sums[l] += abs(value)
    return edges, max(sums)


def weight(n):
    k = sum(n)//2
    d = len(n)
    denom = (2**k * prod(d + 2*j for j in range(k))) // factorial(k)
    return prod(comb(j, j//2) for j in n) / denom


def seeds(states):
    result = {}
    for i, n in enumerate(states):
        if any(j % 2 for j in n):
            continue
        if n[0] not in result:
            result[n[0]] = [0.]*len(states)
        result[n[0]][i] = sqrt(weight(n[1:5])*weight(n[5:]))
    assert all(abs(fsum(t*t for t in v) - 1) < 2e-15 for v in result.values())
    return result


def evolve(edges, bound, x, duration):
    steps = max(1, ceil(abs(duration)*bound/2))
    dt = duration/steps
    y = x[:]
    for _ in range(steps):
        v = y[:]
        for k in range(1, 25):
            a = [0.]*len(x)
            for e, o, r in edges:
                a[o] += r*v[e]
                a[e] -= r*v[o]
            h = dt/k
            v = [h*t for t in a]
            for j, dv in enumerate(v):
                y[j] += dv
    return y


def three(N, theta, t, left, right):
    # Direct propagator of the three-state benchmark, ordering t1=N-4,N-3,N-2.
    f, g = sqrt(6*(N-3)), sqrt(4*(N-2))
    h = f*f + g*g
    z = theta*sqrt(h)
    def amplitude(u):
        a = f if u == N-4 else g
        if t == N-3:
            return a*sin(z)/sqrt(h)
        b = f if t == N-4 else g
        return (u == t) + (cos(z)-1)*a*b/h
    return amplitude(left)*amplitude(right)


def stationary(N, E, edges, columns):
    # Pochhammer coefficients by binomial extraction at d = 1,4,9.
    def beta(k, d):
        return prod((d+2*j) for j in range(k)) / (2**k * factorial(k))
    vector = []
    for a, v in columns.items():
        b, c = 3*N-E-2*a, E-2*N+a
        factor = (-1)**(c//2)*sqrt(beta(a//2,1)*beta(b//2,4)*beta(c//2,9))
        vector.append([x*factor for x in v])
    x = list(map(fsum,zip(*vector)))
    z = sqrt(fsum(t*t for t in x))
    y = [0.]*len(x)
    for e, o, r in edges:
        y[o] += r*x[e]
    assert sqrt(fsum(t*t for t in y)) <= 5e-14*z
    return x


def calculate():
    for N in range(0, 9, 2):
        for E, states in cartesian(N).items():
            edges, bound = transitions(states)
            columns = seeds(states)
            first = max(0, 2*N-E)
            last = (3*N-E)//2
            assert sorted(columns) == [t for t in range(first, last+1) if t % 2 == 0]
            dark = stationary(N, E, edges, columns)
            for theta in (.15, .30):
                columns = {k: evolve(edges, bound, v, .15) for k, v in columns.items()}
                check = stationary(N, E, edges, columns)
                assert max(abs(x-y) for x,y in zip(check,dark)) < 2e-13
                for left, right in combinations_with_replacement(sorted(columns), 2):
                    a = columns[left]
                    b = columns[right]
                    values = []
                    for t in range(first, last+1):
                        value = fsum(x*y for n, x, y in zip(states, a, b) if n[0] == t)
                        if N >= 4 and E == N+4:
                            assert abs(value - three(N, theta, t, left, right)) < 5e-14
                        values.append(value)
                        yield dict(N=N, E=E, theta=theta, left=left, right=right,
                                   t1=t, value=value)
                    assert abs(fsum(values) - (left == right)) < 5e-14


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled.')
    path = root/'cartesian_blocks.csv'
    rows = list(calculate())
    if '--write' in sys.argv:
        assert '--rotated' not in sys.argv
        with path.open('w', newline='') as f:
            out = csv.DictWriter(f, rows[0], lineterminator='\n')
            out.writeheader()
            out.writerows(rows)
    err = 0.
    with path.open() as f:
        for row, saved in zip(rows, csv.DictReader(f), strict=True):
            assert row.keys() == saved.keys()
            assert all(float(saved[k]) == row[k] for k in row if k != 'value')
            err = max(err, abs(float(saved['value']) - row['value']))
    print('Cartesian overlaps', len(rows), 'maximum discrepancy', err)
    assert err < 5e-13
