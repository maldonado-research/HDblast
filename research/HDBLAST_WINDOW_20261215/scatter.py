"""Independent one-dimensional Fock check for two donor species and scattering.

Run python3 -I -B scatter.py (standard library only). V=m. Mode labels are
integer momenta in units 1/m, without wraparound. The free energies commute
with both interactions. Use lambda=1 and the B or F filters on each copy.

The Bernoulli test uses every input at m=4. A separate m=8 evolution uses
one initially occupied donor per species and retains all outgoing momenta.
All tests use exact rational arithmetic. Only printed diagnostics use floats.
See model() for the diagonal basis change that removes square roots.

The measured shift compares N_c + N_d with and without scattering.
The diverted count is N_d, counting both daughter species. At m=8 the
sampled signs and a derivative bound certify one crossing on (0,2].
The sign bracket applies only to this finite input.
"""
from collections import defaultdict
from math import comb, factorial, isqrt, prod
from fractions import Fraction as Q
from functools import lru_cache

STRENGTH = 1
FILLING = Q(1, 4)
D = 2016  # common denominator for the transformed matrix entries
CROSSING = {
    'B': (Q('1.6827565437'), Q('1.6827565438')),
    'F': (Q('1.5868262006'), Q('1.5868262007')),
}


def model(m, case):
    def plateau(radius, j):
        return min(Q(1), max(Q(0), 2-Q(abs(j), 1)/(radius*m)))

    def narrow(j):
        return 4*max(Q(0), 1-Q(4*abs(j), m))

    def wide(j):
        return plateau(Q(3, 4), j)

    def donor(j):
        return plateau(Q(1, 2), j)

    def sink(j):
        return plateau(Q(7, 4), j)

    b, c = (narrow, wide) if case == 'B' else (wide, narrow)
    grid = range(-4*m, 4*m+1)
    # One global ordering for a1,a2,c1,c2,d1,d2. Each dictionary maps
    # momentum to the corresponding single fermion bit.
    momenta = {}
    modes = []
    # Even in F the inverse scattering reaches c modes beyond the narrow
    # cubic support. The mode list must contain all of the wide support.
    for weight in (donor, donor, wide, wide, narrow, sink):
        species = {}
        for j in grid:
            if weight(j):
                bit = 1 << len(momenta)
                species[j] = bit
                momenta[bit] = j
        modes.append(species)
    # Boson occupation in base 16. At most m<=8 donors per flavor.
    assert m in (4, 8)
    ks = [j for j in grid if b(j)]
    shifts = [{k: 4*(i*len(ks)+j) for j, k in enumerate(ks)} for i in range(2)]
    cubic, scatter = defaultdict(list), defaultdict(list)

    # Represent normalized Fock amplitudes as x_s sqrt(W_s / W_input).
    # W_s is the product of occupied mode weights and boson factorials.
    # Then H'_ts = H_ts sqrt(W_s / W_t). In F, n(p) has square class
    # 2^(p mod 2) on the active m=4,8 labels. With p=q-k, splitting this
    # parity between donor and boson removes the remaining radical.
    def parity(j):
        return 2 if case == 'F' and j % 2 else 1

    weights = {bit: wt(j) for sp, wt in zip(modes, (donor, donor, wide, wide, narrow, sink))
               for j, bit in sp.items()}
    for group in modes[:2]:
        for j, bit in group.items():
            weights[bit] *= parity(j)
    bos = {shift: b(k)*parity(k)/m for group in shifts for k, shift in group.items()}

    @lru_cache(maxsize=None)
    def metric(state):
        # There are at most 2m fermions and 2m bosons, so the common
        # multiplier makes every W an integer. It cancels in all ratios.
        ferm, occ = state
        w = prod((weights[z] for z in bits(ferm)), start=D**(4*m))
        while occ:
            shift = ((occ & -occ).bit_length()-1)//4*4
            n = (occ >> shift) & 15
            w *= bos[shift]**n*factorial(n)
            occ -= n << shift
        assert w.denominator == 1
        return w.numerator

    def add(table, removed, created, square, shift=-1, change=0):
        # The bosonic factor sqrt(n+1) cancels on creation. On the
        # reverse edge it becomes n, applied at runtime.
        ratio = prod(weights[z] for z in removed)/prod(weights[z] for z in created)
        if change:
            ratio /= bos[shift]**change
        scaled = D*D*square*ratio
        value = isqrt(scaled.numerator)
        assert value**2 == scaled
        # Lists are in order of action on the ket. Each field acquires
        # parity from all occupied lower modes at that point. Precompute
        # the XOR mask and the sign from earlier flips at the same vertex.
        flip = parity = 0
        for bit in removed+created:
            assert not flip & bit
            if (flip & (bit-1)).bit_count() % 2:
                value = -value
            parity ^= bit-1
            flip ^= bit
        table[removed[0]].append((flip, sum(removed), parity, value, shift, change))

    for i in range(2):
        for q, a in modes[i].items():
            for k in ks:
                p = q-k
                if c(p):
                    r = modes[2+i][p]
                    h = donor(q)*b(k)*c(p)/m
                    add(cubic, (a,), (r,), h, shifts[i][k], 1)
                    add(cubic, (r,), (a,), h, shifts[i][k], -1)
    # S contains d1^dagger d2^dagger c2 c1 and its adjoint. Keep all
    # c modes reached by the inverse quartic, including initially dark ones.
    for p, x in modes[2].items():
        for r, y in modes[3].items():
            for u, z in modes[4].items():
                v = p+r-u
                if v in modes[5]:
                    w = modes[5][v]
                    h = STRENGTH**2*wide(p)*wide(r)*narrow(u)*sink(v)/m**2
                    add(scatter, (x, y), (w, z), h)
                    add(scatter, (z, w), (y, x), h)
    masks = [sum(s.values()) for s in modes]
    inputs = [[modes[i][j] for j in range(-m//2, m//2)] for i in range(2)]
    outside = masks[0]+masks[1]-sum(inputs[0])-sum(inputs[1])
    return cubic, scatter, inputs, masks, outside, momenta, shifts, metric


def bits(n):
    while n:
        site = n & -n
        yield site
        n -= site


def apply(wave, tables):
    out = defaultdict(int)
    for (ferm, bos), amp in wave.items():
        for site in bits(ferm):
            for table in tables:
                for flip, need, parity, value, shift, change in table.get(site, ()):
                    if ferm & flip != need:
                        continue
                    if change:
                        count = (bos >> shift) & 15
                        if change < 0 and not count:
                            continue
                        value *= count if change < 0 else 1
                    sign = -1 if (ferm & parity).bit_count() % 2 else 1
                    after = bos+(change << shift) if change else bos
                    out[ferm ^ flip, after] += sign*amp*value
    return out


def expansion(initial, tables, degree):
    # Integer coefficients (D H')^j |initial> in the transformed basis.
    powers = [{(initial, 0): 1}]
    for _ in range(degree):
        powers.append(apply(powers[-1], tables))
    return powers


def inner(a, b, metric, mask=None):
    return sum(metric(s)*x*b[s]*(1 if mask is None else (s[0] & mask).bit_count())
               for s, x in a.items() if s in b)


def coefficient(powers, n, mask, metric, base):
    # The zeroth vector is killed by the measured number observable.
    return sum(Q((-1)**(n//2+j)*inner(powers[j], powers[n-j], metric, mask),
                 factorial(j)*factorial(n-j)*D**n*base)
               for j in range(max(1, n-len(powers)+1), min(n, len(powers))))


def check_sector(powers, initial, masks, momenta, shifts):
    total = sum(momenta[z] for z in bits(initial))
    occupied = [(initial & masks[i]).bit_count() for i in range(2)]
    seen = set()
    for wave in powers:
        for ferm, bos in wave:
            if (ferm, bos) in seen:
                continue
            seen.add((ferm, bos))
            p = sum(momenta[z] for z in bits(ferm))
            for i in range(2):
                nb = 0
                for k, shift in shifts[i].items():
                    n = (bos >> shift) & 15
                    nb += n
                    p += n*k
                assert nb == (ferm & (masks[i+2]+masks[i+4])).bit_count()
                assert occupied[i] == nb+(ferm & masks[i]).bit_count()
            assert (ferm & masks[4]).bit_count() == (ferm & masks[5]).bit_count()
            assert p == total
    return len(seen)


def compare(initial, system, m, degree):
    cubic, scatter, _, masks, _, momenta, shifts, metric = system
    free = expansion(initial, (cubic,), degree)
    full = expansion(initial, (cubic, scatter), degree)
    if m == 4:
        check_sector(full, initial, masks, momenta, shifts)
    n1, n2 = [(initial & masks[i]).bit_count() for i in range(2)]
    total, diverted = sum(masks[2:]), sum(masks[4:])
    scale = Q(4*STRENGTH**2*n1*n2, m)
    base = metric((initial, 0))
    # At order three the extra amplitude is S A^2 before the factorial.
    # Its return is tested by an independent overlap.
    outward = apply(full[2], (scatter,))
    returned = apply(outward, (scatter,))
    assert inner(outward, outward, metric) == scale*D**6*base
    assert inner(full[2], returned, metric) == scale*D**6*base
    for n in (2, 4, 6):
        delta = (coefficient(full, n, total, metric, base)
                 - coefficient(free, n, total, metric, base))
        d = coefficient(full, n, diverted, metric, base)
        target = scale if n == 6 else Q(0)
        assert delta == -target/90 and d == target/18
    return delta, d, free, full


def mixture(case):
    m = 4
    system = model(m, case)
    band = system[2][0]+system[2][1]
    terms = []
    for index in range(1 << (2*m)):
        initial = sum(bit for j, bit in enumerate(band) if index & (1 << j))
        delta, d, _, _ = compare(initial, system, m, 5)
        n = index.bit_count()
        prob = FILLING**n*(1-FILLING)**(2*m-n)
        terms.append((prob, prob*delta, prob*d))
    weight, delta, d = [sum(row[j] for row in terms) for j in range(3)]
    assert weight == 1
    delta, d = delta/(2*m*FILLING), d/(2*m*FILLING)
    assert delta == -STRENGTH**2*FILLING/45
    assert d == STRENGTH**2*FILLING/9
    print(f'm=4 {case}, {len(terms)} inputs, per mean donor t^6: {delta} {d}')


def observe(powers, t, masks, metric, base):
    # One donor of each flavor. Form the degree d-1 wave with a common
    # denominator, separating real and imaginary parts before squaring.
    d = len(powers)-1
    den = factorial(d)*(D*t.denominator)**d
    wave = [defaultdict(int), defaultdict(int)]
    for j, vector in enumerate(powers[:-1]):
        factor = (-1)**(j//2)*t.numerator**j*(den//(factorial(j)*(D*t.denominator)**j))
        for key, a in vector.items():
            wave[j % 2][key] += factor*a
    # The integral remainder of the unitary series is bounded in norm
    # by |t|^d ||H^d psi|| / d!. Every observable here is bounded by 2.
    # Thus each expectation error is <= 2(2e+e^2) < 5e.
    e = Q(1, 10**16)
    assert (inner(powers[d], powers[d], metric)*t.numerator**(2*d)
            < e**2*base*den**2)
    return [Q(sum(inner(v, v, metric, mask) for v in wave), base*den**2)
            for mask in masks]


def monotonicity(full, free, total, metric, base):
    """Certify that the raw count shift divided by t^6 increases for 0<t<=2.

    Set z=t^2, x=t/2 and e=10^-16. For each degree-39 wave p, observe()
    at 2 bounds ||psi-p|| by e*x^40 via the integral remainder. Applying
    the same argument to psi' gives ||psi'-p'|| <= 20*e*x^39. Also
    ||psi'||=||H psi_0||=sqrt(2) and ||p||<=2. For N bounded by 2 the
    count derivative error is <=4(20*2+2)e*x^39. Thus the difference E
    between the true and approximate count shifts obeys |E|<=10e*x^40,
    |E'|<=400e*x^39. The error in the z derivative of the quotient is

       |E'/(2 t^7) - 3E/t^8| <= (400/256+30/256)e < 2e.

    The approximate quotient is a polynomial in z. Express its derivative
    at z=4u in the Bernstein basis on [0,1], a nonnegative partition of
    unity. The jth power u^j has coefficients C(i,j)/C(degree,j).
    """
    assert len(full) == len(free) == 41
    for wave in (full, free):
        assert inner(wave[1], wave[1], metric) == 2*base*D**2

    def shift(n):
        return (coefficient(full[:-1], n, total, metric, base)
                - coefficient(free[:-1], n, total, metric, base))

    a = [(j+1)*shift(8+2*j)*4**j for j in range(36)]
    lower = min(sum(a[j]*comb(i, j)/comb(35, j) for j in range(i+1))
                for i in range(36))
    assert lower > Q(16, 100000)
    print(f' minimum Bernstein coefficient {float(lower):.10g}')


def evolved(case):
    m = 8
    system = model(m, case)
    _, _, inputs, masks, outside, momenta, shifts, metric = system
    initial = inputs[0][0]+inputs[1][-1]
    delta, d, free, full = compare(initial, system, m, 40)
    states = check_sector(full, initial, masks, momenta, shifts)
    assert len({ferm & masks[4] for (ferm, _), a in full[3].items()
                if a and ferm & masks[4]}) == 3
    total, diverted = sum(masks[2:]), sum(masks[4:])
    print(f'm=8 {case}, {states} basis states checked, raw t^6: {delta} {d}')
    base = metric((initial, 0))
    tol = Q(1, 10**15)
    left, right = CROSSING[case]
    assert 1 < left < right < 2
    for t in (Q(1, 4), Q(1), left, right, Q(2)):
        y, yd, back = observe(full, t, [total, diverted, outside], metric, base)
        y0, = observe(free, t, [total], metric, base)
        # Without S, the two donors evolve independently with 2 sin²(t).
        cos2t = sum((-1)**j*(2*t)**(2*j)/factorial(2*j) for j in range(20))
        assert (2*t)**40/factorial(40) < tol/2
        assert abs(y0-(1-cos2t)) < tol
        assert (1 if t >= right else -1)*(y-y0) > tol and min(yd, back) > tol
        print(f' t={float(t):.10f} change={float(y-y0):.10g} diverted={float(yd):.10g} '
              f'donors outside={float(back):.10g}')
    monotonicity(full, free, total, metric, base)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for scenario in 'BF':
        mixture(scenario)
        evolved(scenario)
