"""Independent one-dimensional finite-window check using sparse Fock states.

Run python3 -I -B fock.py. Standard library only. Momenta are integer labels
divided by m. Donors occupy the half-open band [-1/2,1/2) independently.
Free energies are resonant. All omitted labels have zero coupling.
The printed coefficients and counts are totals. The final field also
gives Y per mean donor. Truncation bounds do not include roundoff.
See ladder.md for the separate three-dimensional certificate.
"""
from collections import defaultdict
from math import comb, fsum, sin, sqrt


def model(m, case):
    def a(j):
        return min(1., max(0., 2-2*abs(j)/m))

    def narrow(j):
        return 4*max(0., 1-4*abs(j)/m)

    def wide(j):
        return min(1., max(0., 2-4*abs(j)/(3*m)))

    b, c = (narrow, wide) if case == 'B' else (wide, narrow)
    qgrid = range(1-m, m)
    grid = range(-2*m, 2*m+1)
    kgrid = [k for k in grid if b(k)]
    pgrid = [p for p in grid if c(p)]
    # Fermionic bits, low to high, are donors followed by daughter fermions.
    # Boson occupations occupy separate base-16 digits, enough for m <= 8.
    fermion_bits = (1 << len(qgrid))-1
    assert m in (4, 8)
    couplings, edges = [], []
    for i, q in enumerate(qgrid):
        for j, k in enumerate(kgrid):
            p = q-k
            if not c(p):
                continue
            w = a(q)*b(k)*c(p)/m
            couplings.append((q, k, p, w))
            d, r = 1 << i, 1 << (len(qgrid)+pgrid.index(p))
            edges.append((d, r, r-2*d, 4*j, sqrt(w)))
    band = [qgrid.index(q) for q in range(-m//2, m//2)]
    return fermion_bits, band, couplings, edges


def action(v, edges, divisor):
    """H v / divisor in the occupation basis, with the adjoint included."""
    out = defaultdict(float)
    for (occ, bos), amp in v.items():
        a = amp/divisor
        for d, r, between, shift, h in edges:
            if bool(occ & d) == bool(occ & r):
                continue
            n = (bos >> shift) & 15
            if occ & d:
                factor, after = sqrt(n+1), bos+(1 << shift)
            elif n:
                factor, after = sqrt(n), bos-(1 << shift)
            else:
                continue
            sign = -1 if (occ & between).bit_count() % 2 else 1
            out[occ ^ d ^ r, after] += sign*factor*h*a
    return out


def overlap(left, right, mask):
    if len(left) > len(right):
        left, right = right, left
    return fsum((key[0] & mask).bit_count()*a*right.get(key, 0.)
                for key, a in left.items())


def reference(couplings, active, f):
    gamma, boson, fermion = (defaultdict(float) for _ in range(3))
    for q, k, p, w in couplings:
        if q in active:
            gamma[q] += w
            boson[k] += f*w
            fermion[p] += f*w
    def sq(x):
        return fsum(v*v for v in x.values())

    return f*fsum(gamma.values()), (sq(boson)-sq(fermion)-f*sq(gamma))/3


def series(mask, initial, edges):
    powers = [{(initial, 0): 1.}]
    for i in range(1, 7):
        powers.append(action(powers[-1], edges, i))
    coeffs = []
    for n in (2, 4, 6):
        coeffs.append(fsum((-1)**(n//2-j)*overlap(powers[j], powers[n-j], ~mask)
                          for j in range(1, n)))
    return coeffs, powers


def observe(powers, time, observable, limit):
    """Real-time expectation, with the first omitted vector bounding the error.

    The integral remainder for the unitary gives ||error|| <=
    time^d ||H^d psi|| / d!, where d is the last index in powers. For each
    basis ket the parity of its pair count fixes whether its amplitude is
    real or imaginary. Drop the common -i on odd-count kets.
    """
    wave = defaultdict(float)
    for j, vector in enumerate(powers[:-1]):
        scale = (-1)**(j//2)*time**j
        for state, amp in vector.items():
            wave[state] += scale*amp
    error = time**(len(powers)-1)*sqrt(fsum(v*v for v in powers[-1].values()))
    norm = fsum(v*v for v in wave.values())
    assert abs(norm-1) <= 2*error+error*error+1e-12
    y = fsum((state[0] & observable).bit_count()*v*v for state, v in wave.items())
    # Bound the square of the observable's square-root norm.
    return y, 2*sqrt(limit*y)*error+limit*error*error


def long_time(m, case, mask, band, edges):
    # One donor at each end of the prepared band. Retain every momentum
    # allowed by the form factor, even if it was empty at the initial time.
    initial = (1 << band[0]) | (1 << band[-1])
    outside = mask ^ sum(1 << j for j in band)
    powers = [{(initial, 0): 1.}]
    for i in range(1, 25):
        powers.append(action(powers[-1], edges, i))
    results = []
    for observable in (~mask, outside):
        y, err = observe(powers, .5, observable, 2)
        y0, err0 = observe(powers[:17], .5, observable, 2)
        assert abs(y-y0) <= err+err0+1e-12
        results.append(y)
    y, reverse = results
    if m == 4:
        # Two-donor common-boson ladder has links sqrt(2), 2. Common
        # fermion allows just a single bright pair with rate sqrt(2).
        expected = (sin(sqrt(6)/2)**2/3 + 16*sin(sqrt(6)/4)**4/9
                    if case == 'B' else sin(sqrt(2)/2)**2)
        assert abs(y-expected) < 1e-12 and reverse == 0
    else:
        assert reverse > 1e-4 and err < 1e-12
    print(f'two donors at t=.5: pairs {y:.11g}, donors outside band {reverse:.11g}')


def cluster6(data, m, f):
    # Each closed sixth-order path touches at most three distinct donor
    # labels, so its diagonal product-state average has degree <= 3 in f.
    # Recover the cubic using only pure inputs with <= 3 initial donors.
    sums = [fsum(v[2] for n, v in data if n == k) for k in range(4)]
    return fsum(f**j*(-1)**(j-k)*comb(m-k, j-k)*sums[k]
                for j in range(4) for k in range(j+1))


def main():
    time = .05
    for m in (4, 8):
        for case in 'BF':
            mask, band, couplings, edges = model(m, case)
            data = []
            peak, discrepancy = 0, 0.
            for bits in range(1 << m):
                initial = sum(1 << bit for j, bit in enumerate(band) if bits & (1 << j))
                n = bits.bit_count()
                coeffs, powers = series(mask, initial, edges)
                direct = reference(couplings, [j-m//2 for j in range(m) if bits & (1 << j)], 1)
                discrepancy = max(discrepancy, *(abs(a-b) for a, b in zip(coeffs, direct)))
                if m == 4:
                    check6 = (n*(2*n*n-26*n+26) if case == 'B' else 2*n**3)/45
                    assert abs(coeffs[2]-check6) < 1e-11
                y, err = observe(powers, time, ~mask, n)
                data.append((n, coeffs+[y, err]))
                peak = max(peak, max(map(len, powers)))
            assert discrepancy < 1e-10
            print(f'm={m} {case} cases={len(data)} max coefficient error={discrepancy:.2g} peak={peak}')
            print('f  t^2  t^4  t^6  total(.05)  truncation_bound  Y(.05)')
            for f in (.5, .75):
                averages = [fsum(f**n*(1-f)**(m-n)*v[j] for n, v in data)
                            for j in range(5)]
                c2, c4, c6, y, err = averages
                a, b = reference(couplings, range(-m//2, m//2), f)
                assert max(abs(c2-a), abs(c4-b)) < 1e-10
                assert abs(c6-cluster6(data, m, f)) < 1e-10
                if m == 8 and f == .5:
                    # Independent signed diagrams, in total count units.
                    assert abs(c6-(-3889/2560 if case == 'B' else 20743/23040)) < 1e-11
                sign = 1 if case == 'B' else -1
                assert sign*(y-c2*time*time) > err + 1e-12
                print(f, *(f'{x:.11g}' for x in averages), f'{y/(m*f):.11g}')
            long_time(m, case, mask, band, edges)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
