"""Exact quartic check with noncommuting scattering rotations.

Run python3 -I -B variance.py. All assertions use rational arithmetic.

Cubic intervals have signed areas a_i. A kick between adjacent intervals
acts unitarily on sector 2 and leaves sectors 0,1 invariant. This is an
exact pulse protocol, realizable by turning off the cubic coupling while
implementing each kick. Within each cubic interval H=A+A^T is constant.

The calculation multiplies truncated wave propagators in the original
frame. Independently, it integrates the proposed two-time kernel and the
variance expression in the scattering frame. Negative areas give oriented
integrals, for which positivity of an ordinary variance no longer applies.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def norm2(v):
    return sum(x*x for x in v)


def transpose(m):
    return tuple(zip(*m))


def times(m, v):
    return tuple(sum(a*b for a, b in zip(row, v)) for row in m)


def rotation(i, j, c, s):
    assert c*c+s*s == 1
    r = [[Q(a == b) for b in range(3)] for a in range(3)]
    r[i][i], r[j][j], r[i][j], r[j][i] = c, c, -s, s
    return r


# Two examples. Sectors have dimensions 1, 2, 3 in the first. The
# three-state chain in the second uses a phase pi on its final state.
V = (1, 2)
M = ((1, 1), (1, -1), (2, 1))
R = rotation(0, 1, Q(3, 5), Q(4, 5))
T = rotation(1, 2, Q(5, 13), Q(-12, 13))
ID = rotation(0, 2, Q(1), Q(0))
CHAIN = ((1,), ((1,),))
FLIP = ((-1,),)


def evolve(areas, kicks, v, m, order):
    # A|0> = v and A acting on sector 1 has matrix m. Use a Hermitian
    # off-diagonal Hamiltonian for the entire evolution, including returns.
    cut = 1+len(v)
    number = (0,)+(1,)*len(v)+(2,)*len(m)
    dim = len(number)

    def h(w):
        top = sum(a*b for a, b in zip(v, w[1:cut]))
        middle = tuple(w[0]*a+b for a, b in zip(v, times(transpose(m), w[cut:])))
        return (top,)+middle+times(m, w[1:cut])

    # Wave = sum_j (-i epsilon)^j w_j. Propagate all input coefficients
    # through the entire next exponential before applying the next kick.
    wave = [(Q(1),)+(Q(0),)*(dim-1)]
    for i, area in enumerate(areas):
        after = [[Q(0)]*dim for _ in range(order+1)]
        for j, w in enumerate(wave):
            for n in range(order-j+1):
                for k, x in enumerate(w):
                    after[j+n][k] += x
                if n < order-j:
                    w = tuple(area*x/(n+1) for x in h(w))
        wave = [tuple(w) for w in after]
        if i < len(kicks):
            wave = [w[:cut]+times(kicks[i], w[cut:]) for w in wave]
    return number, wave


def coefficient(result, n):
    number, wave = result
    assert n % 2 == 0
    return sum((-1)**(n//2+j)*a*b*k for j in range(n+1)
               for a, b, k in zip(wave[j], wave[n-j], number))


def integrals(areas, kicks, w):
    # For s in interval i, z=U^T w is constant and W=s z - integral z
    # is constant too. For a signed schedule "earlier" means earlier in
    # time, regardless of whether cumulative exposure increases.
    x, total = Q(0), sum(areas)
    prefix = [Q(0)]*len(w)
    first = [Q(0)]*len(w)
    second = kernel = Q(0)
    history = []
    for i, area in enumerate(areas):
        z = w
        for r in reversed(kicks[:i]):
            z = times(transpose(r), z)
        assert norm2(z) == norm2(w)
        y = x+area
        for mass, earlier in history:
            dist = norm2([a-b for a, b in zip(z, earlier)])
            kernel -= mass*(y*y-x*x-total*area)*dist
        history.append(((y*y-x*x)/2, z))
        W = [x*a-b for a, b in zip(z, prefix)]
        second += area*norm2(W)
        for k, a in enumerate(z):
            first[k] += area*W[k]
            prefix[k] += area*a
        x = y
    # Expanded form remains defined even at total=0.
    return kernel, (norm2(first)-total*second)/2


def compare(areas, kicks, model):
    assert len(areas) == len(kicks)+1
    v, m = model
    actual = evolve(areas, kicks, v, m, 4)
    base = evolve([sum(areas)], [], v, m, 4)
    assert coefficient(actual, 2) == coefficient(base, 2)
    delta = coefficient(actual, 4)-coefficient(base, 4)
    kernel, variance = integrals(areas, kicks, times(m, v))
    assert delta == kernel == variance
    if min(areas) >= 0:
        assert delta <= 0
    return delta


def truncated_count(result, eps):
    number, wave = result
    return sum(k*sum(sum((-1)**(j//2)*eps**j*wave[j][i]
                         for j in range(r, len(wave), 2))**2 for r in (0, 1))
               for i, k in enumerate(number))


def counterexample(areas, expected):
    kicks = [FLIP]*(len(areas)-1)
    delta = compare(areas, kicks, CHAIN)
    assert delta == expected > 0
    # Check the actual increase at epsilon=1/4. In the chain ||H||<=2,
    # sum |a_i|<=2, so differentiated unitary products give order-12
    # wave remainder <= (2*2/4)^13 / 13! = e. In detail, the 13th
    # derivative is bounded by (sum |a_i| ||H||)^13 via Leibniz.
    # For ||N||=2 each expectation error is at most 2(2e+e^2) < 5e.
    assert sum(map(abs, areas)) <= 2
    a = truncated_count(evolve(areas, kicks, *CHAIN, 12), Q(1, 4))
    b = truncated_count(evolve([sum(areas)], [], *CHAIN, 12), Q(1, 4))
    assert a-b > Q(10, factorial(13))
    print('signed areas', *(str(x) for x in areas),
          'quartic', delta, 'shift at epsilon=1/4', float(a-b))


def main():
    w = times(M, V)
    assert times(T, times(R, w)) != times(R, times(T, w))
    areas = (Q(1, 7), Q(2, 7), Q(3, 7), Q(1, 7))
    cases = [compare(areas, kicks, (V, M)) for kicks in product((ID, R, T), repeat=3)]
    assert sum(x == 0 for x in cases) == 1
    print('nonnegative schedules', len(cases), 'strictly negative', sum(x < 0 for x in cases))
    print('quartic R,T,R', compare(areas, [R, T, R], (V, M)))
    assert compare((Q(3, 4), Q(1, 4)), [FLIP], CHAIN) == -Q(27, 128)
    counterexample((Q(1), Q(-1, 2)), Q(1))
    counterexample((Q(1), Q(-1)), Q(2))
    # Reversal even with 0<=x<=X=1 throughout and net scattering identity.
    counterexample((Q(3, 4), Q(-1, 2), Q(3, 4)), Q(3, 16))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
