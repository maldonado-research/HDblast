"""Numerical stress test of the spectral gap bound for positive mixtures.

Requires Python 3.10+ and mpmath 1.3.0. Run python3 -I -B spectra.py.
We diagonalize the full real first-order system, including repeated rates.
The cleared polynomial is used only for residuals. Numerical comparisons
near a triple root have limited precision and do not prove the bound.
"""
from random import Random

from mpmath import mp


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def bound(W, d):
    """Predicted gap and, when attained, a single optimizing rate."""
    if d >= W/5:
        return (W-d)/(4*mp.sqrt(d)), (W+d)/(2*mp.sqrt(d))
    if d >= W/9:
        m = mp.sqrt((W-3*d)/2)
        return m, 3*m
    return mp.sqrt(3*d), None


def polynomial(s, d, mixture):
    """Product of s+u_j times F(s), valid even at a repeated pole."""
    p, q = s*s+d, mp.one
    for L, u in mixture:
        p, q = (s+u)*p+L*s*q, (s+u)*q
    return p


def spectrum(W, d, mixture):
    require(0 < d < W and all(L > 0 and u > 0 for L, u in mixture),
            'Positive mixture required')
    require(abs(mp.fsum(L for L, u in mixture)+d-W) < mp.mpf('1e-70'),
            'Incorrect total strength')
    # X = sqrt(d) x, x' = v, y_j' = sqrt(L_j) v - u_j y_j.
    # Then v' = -sqrt(d) X - sum_j sqrt(L_j) y_j.
    M = mp.matrix(2+len(mixture))
    M[0, 1], M[1, 0] = mp.sqrt(d), -mp.sqrt(d)
    for j, (L, u) in enumerate(mixture, 2):
        M[1, j], M[j, 1], M[j, j] = -mp.sqrt(L), mp.sqrt(L), -u
    roots = mp.eig(M, right=False)
    # All coefficients are positive, so P(|s|) scales the absolute residual.
    residual = max(abs(polynomial(s, d, mixture))/polynomial(abs(s), d, mixture)
                   for s in roots)
    # Vieta's constant term also checks that roots were counted with multiplicity.
    product = mp.fprod(-s for s in roots)/(d*mp.fprod(u for L, u in mixture))
    error = max(residual, abs(product-1))
    require(error < mp.mpf('1e-42'), 'Eigenvalue residual or product')
    gap = -max(mp.re(s) for s in roots)
    limit, rate = bound(W, d)
    require(0 < gap <= limit+mp.mpf('1e-21'), 'Stability or gap bound')
    if rate is None:
        require(gap < limit, 'Strict gap bound')
    return gap, error, roots


def mixtures(cases):
    """Fixed seed, logarithmically distributed strengths and rates."""
    rng = Random(930147)

    def draw():
        return mp.power(10, mp.mpf(rng.randint(-400, 400))/100)

    for W, d in cases:
        for n in range(1, 7):
            weights = [draw() for _ in range(n)]
            scale = (W-d)/mp.fsum(weights)
            rates = [draw() for _ in weights]
            if n == 3:
                rates[1] = rates[0]
            if n == 4:
                rates[1] = rates[0]*(1+mp.mpf('1e-18'))
            yield W, d, [(w*scale, u) for w, u in zip(weights, rates)]

    # Start with a cubic having three distinct negative real roots. Add
    # weak, distinct modes to sample all-real spectra in higher dimensions.
    small = mp.mpf('1e-5')
    for n in range(6):
        extra = [(small, mp.mpf(u)) for u in ('0.01', '0.1', '1', '10', '100')[:n]]
        yield mp.one, mp.one/16, [(mp.mpf(15)/16-n*small, mp.mpf(2))]+extra


def main():
    with mp.workdps(80):
        unit = mp.one
        eps = mp.mpf('1e-8')
        ds = [unit/10000, unit/16, unit/9-eps, unit/9, unit/9+eps, unit/6,
              unit/5-eps, unit/5, unit/5+eps, unit/2, 99*unit/100]
        cases = [(unit, d) for d in ds]
        e = 9*unit/5
        W = 3/e**2+1/(1+e**2)
        cases.append((W, W-3*mp.sqrt(1+e**2)/(4*e)))  # h = 1

        errors = []
        real = pairs = 0
        for W, d, mix in mixtures(cases):
            gap, err, roots = spectrum(W, d, mix)
            errors.append(err)
            if max(abs(mp.im(s)) for s in roots) < mp.mpf('1e-35'):
                real += 1
            else:
                pairs += 1
        require(real >= 6 and pairs >= 1, 'Spectral coverage')
        print('Sampled mixtures', real+pairs, 'all real', real, 'with complex roots', pairs)

        print('Single-rate optimizers and equal-rate splits')
        print('W, d, rate, computed gap, max absolute gap error')
        for W, d in cases:
            m, u = bound(W, d)
            if u is None:
                continue
            deviations = []
            for n in (1, 3):
                gap, err, roots = spectrum(W, d, [((W-d)/n, u)]*n)
                errors.append(err)
                deviations.append(abs(gap-m))
                require(sum(abs(s+u) < mp.mpf('1e-35') for s in roots) == n-1,
                        'Repeated-rate multiplicity')
            # At d = W/9 the cubic is (s+m)^3. Root errors can scale
            # as the cube root of the coefficient errors.
            tolerance = mp.mpf('1e-21' if d == W/9 else '1e-48')
            require(max(deviations) < tolerance, 'Optimizing rate')
            print(*(mp.nstr(x, 14) for x in (W, d, u, gap)), mp.nstr(max(deviations), 5))

        print('Fast-rate sequence')
        print('d, fast rate, computed gap, distance to supremum')
        for d in (unit/100, unit/16):
            m = mp.sqrt(3*d)
            previous = m
            for exponent in (3, 6, 12, 18, 24, 30):
                fast = mp.mpf(10)**exponent
                gap, err, roots = spectrum(unit, d, [(8*d, 3*m), (unit-9*d, fast)])
                errors.append(err)
                require(0 < m-gap < previous, 'Sampled fast-rate sequence')
                previous = m-gap
                print(*(mp.nstr(x, 14) for x in (d, fast, gap)), mp.nstr(previous, 6))
            require(previous < mp.mpf('1e-9'), 'Fast-rate proximity')
        print('Spectra checked', len(errors))
        print('Maximum scaled polynomial or relative product error', mp.nstr(max(errors), 5))


if __name__ == '__main__':
    main()
