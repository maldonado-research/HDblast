"""Field-only work and thermal witnesses after sudden release. Standard library."""
import csv
import math
import sys
from fractions import Fraction
from heapq import heappop, heappush
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Keep assertions enabled")


def read(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


def levels(M, size, radial):
    """Lowest free energies including degeneracy, in the full or invariant space."""
    top = 2*size
    ways = [1]+[0]*top
    for n in range(1, M+1):
        step = 2*n if radial else n
        for _ in range(1 if radial else n*n):
            for i in range(step, top+1):
                ways[i] += ways[i-step]
    ret = []
    for i, count in enumerate(ways):
        ret += [i]*min(size-len(ret), count)
        if len(ret) == size:
            return ret
    raise AssertionError("Insufficient levels")


def match(M, E):
    """Root of the thermal energy relation with z=exp(-beta)."""
    def energy(z):
        return math.fsum(n**3*z**n/(1-z**n) for n in range(1, M+1))
    if E == 0:
        return 0.
    l, r = 0., 1.
    for _ in range(85):
        x = (l+r)/2
        if energy(x) < E:
            l = x
        else:
            r = x
    assert abs(energy(r)-E) < 1.e-10
    return r


def thresholds(z, M):
    vac = math.prod((1-z**n)**(n*n) for n in range(1, M+1))
    parity = math.prod((1+z**n)**(-n*n) for n in range(1, M+1))
    radial = vac/math.prod(1-z**(2*n) for n in range(1, M+1))
    return vac, parity, radial


# Exact integer enclosures on a dyadic partition for the normalized CSV spectra.
Q = 10**18
D = 2**44
TOL = Q//10**7


def upper(a, b):
    return (a+b-1)//b


def extrema(M, spec, energies):
    """Enclose the smallest distance over temperatures. None tests counts."""
    low = [int(x*Q) for x in spec]
    high = [math.ceil(x*Q) for x in spec]
    denom = D**sum(n**3 for n in range(1, M+1))

    def vacuum(p):
        return Q*math.prod((D**n-p**n)**(n*n) for n in range(1, M+1))

    def evaluate(l, r):
        f = vacuum(l)
        if energies is None:
            pe = math.prod((D**n+l**n)**(n*n) for n in range(1, M+1))
            known = (Q*denom)//pe-max(0, upper(f, denom)-low[0])
            bound = upper(Q*denom, pe)-max(0, vacuum(r)//denom-high[0])
        else:
            j, small, large = 0, f//denom, upper(f, denom)
            known = bound = 0
            for lo, hi, energy in zip(low, high, energies, strict=True):
                while j < energy:
                    small, large = (small*l)//D, upper(large*r, D)
                    j += 1
                known += min(lo, small)
                bound += min(hi, large)
        assert known <= bound
        return known, min(bound, Q)

    best, bound = evaluate(0, D)
    todo = [(-bound, 0, D)]
    while -todo[0][0] > best+TOL:
        _, left, right = heappop(todo)
        mid = (left+right)//2
        assert left < mid < right
        for l, r in ((left, mid), (mid, right)):
            value, bound = evaluate(l, r)
            best = max(best, value)
            heappush(todo, (-bound, l, r))
    cap = -todo[0][0]
    assert 0 <= best <= cap <= Q
    # Report the lower bound on distance, rounded down to millionths.
    return (Q-cap)//(Q//10**6)


def one(row, stage, spec):
    M = int(row['M'])
    n = len(spec)
    assert all(x >= y >= 0 for x, y in zip(spec, spec[1:]))
    total = sum(spec)
    assert abs(total-1) < 1.e-8
    spec = [x/total for x in spec]
    weights = list(map(float, spec))
    suffix = '0' if stage == 'ground' else ''
    def get(k):
        return float(row[k+suffix])
    H = 0. if suffix else get('H')
    K, E = get('K'), get('free')
    assert min(H, K, E) >= -1.e-8
    E = max(0., E)
    assert abs(get('purity')-math.fsum(x*x for x in weights)) < 1.e-8
    assert abs(K+get('chi')-float(row['G'])-H) < 1.e-8
    S = -math.fsum(w*math.log(w) for w in weights if w)
    if not suffix:
        # Gaussian extremum of the pump entropy at the observed second moments.
        var_y = get('Y2')-get('mean')**2
        var_p = 2*K+1-get('Y2')-get('Pmean')**2
        assert var_y > 0 and var_p > 0
        mean = math.sqrt(var_y*var_p)-.5
        assert mean >= -1.e-6
        m = max(0., mean)
        ceiling = (1+m)*math.log1p(m) - (m*math.log(m) if m else 0.)
        assert S <= ceiling+1.e-5
    e = levels(M, n, False)
    s = levels(M, n, True)
    P, Ps = (math.fsum(w*x for w, x in zip(weights, lev, strict=True)) for lev in (e, s))
    assert 0 <= P <= Ps <= E+1.e-8 and P <= E/2+1.e-8
    assert all(v <= w/2 for v, w in zip(e, s))
    assert P <= K+1.e-6
    switch = K+E-H
    W, Ws = E-P, E-Ps
    assert abs(W-switch-(H-K-P)) < 1.e-10
    z = match(M, E)
    vac, even, sing = thresholds(z, M)
    Dmatched = 1-math.fsum(min(w, vac*z**v) for w, v in zip(weights, s))
    Dcounts = 1-even+max(0., vac-weights[0])
    assert Dmatched+1.e-10 >= max(1-sing, Dcounts)
    count = extrema(M, spec, None)
    symmetric = extrema(M, spec, s)
    anyU = extrema(M, spec, e)
    assert max(count, anyU) <= symmetric+1
    assert symmetric <= Dmatched*10**6+1
    assert count <= Dcounts*10**6+1
    if M == 1:
        exact = (1-weights[0])/(2-weights[0])
        assert -1.e-10 < exact-count/10**6 < 1.11e-6
    if float(row['g']) == 0:
        assert max(E, abs(Ps), abs(S), abs(W), abs(switch)) < 1.e-6
    return dict(run=row['run'], stage=stage, K=K, free=E, H=H, switch=switch,
                largest=weights[0], entropy=S, passive=P, radial_passive=Ps,
                work=W, radial_work=Ws, net=W-switch, radial_net=Ws-switch,
                matched_z=z, matched_odd=z/(1+z), matched_counts=Dcounts,
                matched_outside=1-sing, matched_radial=Dmatched,
                count_ppm=count, radial_ppm=symmetric, unrestricted_ppm=anyU)


def generate():
    data = {}
    for r in read("schmidt.csv"):
        sequence = data.setdefault((r["run"], r["stage"]), [])
        assert int(r["i"]) == len(sequence)
        sequence.append(Fraction(r["value"]))
    for row in read("results.csv"):
        controls = {}
        for stage in ('ground', 'final'):
            z = one(row, stage, data.pop((row['run'], stage)))
            if stage == 'ground':
                controls = z.copy()
            z['bare_switch'] = z['switch']-float(row['G'])
            z['bare_net'] = z['work']-z['bare_switch']
            for k in ['free', 'switch', 'work', 'net', 'radial_net']:
                z['delta_'+k] = z[k]-controls[k]
            assert abs(z['delta_net']-z['delta_work']+z['delta_switch']) < 1.e-10
            yield z
    assert not data


def checks():
    # First two multiplets have free degeneracies C(floor(E/2)+4,4).
    assert levels(2, 18, False) == [0,1]+[2]*5+[3]*5+[4]*6
    assert levels(2, 8, True) == [0,2,4,4,6,6,8,8]
    # A finite two-point spectrum at M=1 reaches its closest match in the
    # symmetric orbit when 1-lambda_0=z. Check several scales exactly.
    for j in (0, 1, 3, 5):
        v = Fraction(j, 10)
        target = 1-(1-v)*(1+v*v)
        floor = Fraction(extrema(1, [1-v, v], [0, 2]), 10**6)
        assert 0 <= target-floor < Fraction(11, 10**7)
    # For d=4, probability polynomials for the single oscillator and the
    # remaining three multiply to (1-u)^(-2). Check k through 25 pairs.
    seq = []
    for d in [1, 3]:
        a = [Fraction(1)]
        for j in range(25):
            a.append(a[-1]*Fraction(d+2*j, 2*j+2))
        seq.append(a)
    for k in range(26):
        probs = [seq[0][j]*seq[1][k-j]/(k+1) for j in range(k+1)]
        assert sum(probs) == 1
        assert sum(j*p for j,p in enumerate(probs)) == Fraction(k, 4)


if __name__ == '__main__':
    checks()
    rows = list(generate())
    if '--write' in sys.argv:
        with (ROOT/'thermal.csv').open('w', newline='') as f:
            w = csv.DictWriter(f, rows[0], lineterminator='\n')
            w.writeheader()
            w.writerows(rows)
    for curr, saved in zip(rows, read('thermal.csv'), strict=True):
        assert curr.keys() == saved.keys()
        for k, v in curr.items():
            if isinstance(v, str):
                assert v == saved[k]
            elif isinstance(v, int):
                assert v == int(saved[k])
            else:
                assert abs(v-float(saved[k])) < 1.e-11
    print(len(rows), "sudden-release tests with work bounds and thermal distances passed")
