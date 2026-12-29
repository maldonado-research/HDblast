"""Independent standard-library checks of the vacuum coefficient and pulse cost.

The Fourier sums below omit the common 1/(72*(16*pi**2)**2).
Use python3 -IB vacuum_check.py beside switching.csv.
"""
import csv
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import lru_cache
from math import ceil, comb, cos, factorial, fsum, pi, sin
from pathlib import Path


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def multiplicities():
    # Four SU(2) characters. The singlet multiplicity is the weight-zero
    # coefficient minus weight-two, in units of twice the magnetic quantum number.
    chars = {(0, 0): 1}
    cap = 48
    for _ in range(4):
        new = {}
        for (e, m), count in chars.items():
            for n in range(1, cap-e+1):
                for r in range(1-n, n, 2):
                    key = (e+n, m+r)
                    new[key] = new.get(key, 0) + count
        chars = new
    for e in range(cap+1):
        actual = chars.get((e, 0), 0) - chars.get((e, 2), 0)
        j = e//2
        expected = 0 if e % 2 else j*j*(j*j-1)//12
        require(actual == expected, "character multiplicity")
        # Independent integer enumeration by coupling the first and last pair.
        by_pair = 0
        for a in range(1, e-2):
            for b in range(1, e-a-1):
                channels = set(range(abs(a-b)+1, a+b, 2))
                for c in range(1, e-a-b):
                    d = e-a-b-c
                    by_pair += len(channels.intersection(range(abs(c-d)+1, c+d, 2)))
        require(actual == by_pair, "ordered pair enumeration")
        if e % 2 == 0:
            require(Fraction(factorial(4)*actual, 12**2) == Fraction(j**4-j*j, 72),
                    "four-creator normalization")


def derivative(poly):
    return [i*poly[i] for i in range(1, len(poly))]


def product_integral(a, b, centered=False):
    # Average on [0,1] or on [-1,1] for ascending monomial coefficients.
    return sum(x*y/(i+j+1) for i, x in enumerate(a) if x
               for j, y in enumerate(b) if y and (not centered or (i+j) % 2 == 0))


def polynomial(a):
    # Normalized [s(1-s)]**a on [0,1].
    scale = factorial(2*a+1)//factorial(a)**2
    return [Fraction(0)]*a + [Fraction(scale*(-1)**k*comb(a, k)) for k in range(a+1)]


def cost(a, length):
    g = polynomial(a)
    require(product_integral(g, [1]) == 1, "polynomial area")
    gp = derivative(g)
    gpp = derivative(gp)
    b, c = product_integral(gp, gp), product_integral(gpp, gpp)
    require(a != 2 or c == 720, "clamped acceleration")
    return float(c)/length**3 - 4*float(b)/length


def minimum(length):
    # High precision as the closed form subtracts terms O(L) to obtain O(L**5).
    # Integrate the minimizer and its derivatives as polynomials in u=2t/L-1.
    with localcontext() as ctx:
        ctx.prec = 78
        ell = D(str(length))
        coeff = [D(0)]*97
        for k in range(49):
            coeff[2*k] = (-ell**2)**k/factorial(2*k)
        sn = sum(ell*coeff[2*k]/(2*k+1) for k in range(49))
        cs = sum(coeff)
        j = sn-ell*cs-ell**2*sn/3
        require(j > 0, "positive normalizer")
        coeff[0] -= cs+ell*sn/2
        coeff[2] += ell*sn/2
        g = [v*ell/j for v in coeff]
        gp = [v*2/ell for v in derivative(g)]
        gpp = [v*2/ell for v in derivative(gp)]
        # Even g and odd g' give the two conditions at u=-1 as well.
        require(abs(sum(g))+abs(sum(gp)) < D("1e-54"), "clamped conditions")
        require(abs(product_integral(g, [1], True)-1) < D("1e-54"), "area")
        require(sum(gpp) > 0, "nonzero endpoint acceleration")
        exact = 16*ell*sn/j

        def form(p, q):
            return ell*product_integral(p, q, True)

        computed = form(gpp, gpp) - 4*form(gp, gp)
        require(abs(computed/exact-1) < D("1e-54"), "minimum cost")
        # Check vanishing first variation in several clamped zero-area directions.
        for a in (2, 3, 4):
            factor = D(factorial(2*a+1))/(4**a*factorial(a)**2)
            trial = [D(0)]*len(g)
            for k in range(a+1):
                trial[2*k] = factor*(-1)**k*comb(a, k)
            dp = [v*2/ell-w for v, w in zip(derivative(trial), gp)]
            dpp = [v*2/ell for v in derivative(dp)]
            require(abs(form(gpp, dpp)-4*form(gp, dp)) < D("1e-54")*exact,
                    "orthogonality")
        return float(exact)


def transform(a, x):
    # I(2j) = L*exp(i*x)*transform(a,x), x=j*L. The small-x expansion
    # uses even moments. At larger x integrate the polynomial by parts.
    if x < 2:
        value = term = 1.
        for k in range(1, 18):
            term *= -x*x/(2*k*(2*a+2*k+1))
            value += term
        return value
    if a == 2:
        return 15*((3-x*x)*sin(x)-3*x*cos(x))/x**5
    return 105*((15-6*x*x)*sin(x)+(x*x-15)*x*cos(x))/x**7


def fourier(a, length):
    # Tail in the raw positive-frequency sum. For j>N, |transform| <= A/x**(a+1).
    n = ceil(8192/length)
    terms = [(j**4-j*j)*(length*transform(a, j*length))**2 for j in range(2, n+1)]
    prob = fsum(terms)
    target = pi*cost(a, length)/32
    roundoff = 3e-12*target
    bound = (16 if a == 2 else 106)**2 / (length**(2*a)*n**(2*a-3)*(2*a-3))
    require(-roundoff <= target-prob <= bound+roundoff, "Parseval tail")
    if a == 2:
        # Leading tail 225/L**4 times sum sin(jL)**2/j**2. Bound the cosine
        # remainder by summation by parts using |sum exp(2ijL)| <= 1/sin(L).
        r = n*length
        eps = 3/r+3/r**2
        leading = 225/(2*length**4*n)
        error = 225/length**4*((1+1/sin(length))/(2*n*n) +
                               (2*eps+eps**2)/n+(1+eps)**2/(3*n**3))
        require(abs(target-prob-leading) <= error+roundoff, "quartic remainder")
        # Its work sum diverges logarithmically. Use the sextic for finite work.
        return abs(target-prob-leading)/target
    work = fsum(2*j*v for j, v in enumerate(terms, 2))
    work_tail = 106**2/(length**6*n**2)
    require(work_tail/work < 1e-6, "sextic work convergence")
    require(work > (2*pi/length)*target, "work inequality using the partial sum")
    return abs(target-prob)/target


def one_homogeneous(j, cutoff):
    # Count ordered b,c,d >= 2 with sum 2j-1, each <= j-1 (triangle) and <= M.
    # The deficits (j-1-b,...) sum to j-2. Exclude the three axes with b=1,
    # c=1 or d=1. Once j>=M+2 all deficits are positive and axes are absent.
    if j < 4 or 2*j > 3*cutoff+1:
        return 0
    if j <= cutoff+1:
        return comb(j, 2)-3
    return comb(3*cutoff-2*j+3, 2)


@lru_cache(None)
def finite_counts(cutoff):
    # Pair overlap for ordered n_i of sum 2j is the positive part of
    # min_i(n_i,j-n_i). For each r>=1 count tuples with overlap >=r by
    # inclusion-exclusion on four variables in [r,min(M,j-r)].
    counts = []
    for j in range(2, 2*cutoff+1):
        total = 0
        for r in range(1, j//2+1):
            width = min(j-r, cutoff)-r+1
            shifted = 2*j-4*r
            for k, sign in enumerate((1, -4, 6, -4, 1)):
                top = shifted-k*width
                if top < 0:
                    break
                total += sign*comb(top+3, 3)
        require(0 <= 4*one_homogeneous(j, cutoff) <= total, "single-leg subset")
        if j <= cutoff+1:
            require(total == j*j*(j*j-1)//12, "unclipped multiplicity")
        counts.append(total)
    return counts


def table_check():
    for cutoff in range(2, 25):
        direct = [0]*(2*cutoff+1)
        for b in range(2, cutoff+1):
            for c in range(2, cutoff+1):
                for d in range(2, cutoff+1):
                    if (b+c+d) % 2 and abs(b-c) < d < b+c:
                        direct[(b+c+d+1)//2] += 1
        require(direct == [one_homogeneous(j, cutoff) for j in range(len(direct))],
                "axis exclusion")
    with Path(__file__).with_name("switching.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    labels = {(r["grid"], r["src"], r["case"], r["cutoff"]) for r in rows}
    require(len(labels) == len(rows) == 152, "grid coverage")
    worst = 0.
    for row in rows:
        length, cutoff = float(row["eta"]), int(row["cutoff"])
        counts = finite_counts(cutoff)
        scale = (length/(16*pi**2))**2/6
        terms = [scale*transform(3, j*length)**2 for j in range(2, 2*cutoff+1)]
        p = [v*n for v, n in zip(terms, counts)]
        odd = fsum(4*one_homogeneous(j, cutoff)*v for j, v in enumerate(terms, 2))
        work = fsum(2*j*v for j, v in enumerate(p, 2))
        for key, value in (("odd_vacuum", odd), ("vacuum_p", fsum(p)), ("vacuum_work", work)):
            residual = abs(value/float(row[key])-1)
            require(residual < 3e-12, key)
            worst = max(worst, residual)
    print(f"Verified three vacuum columns in {len(rows)} rows, max relative residual {worst:.3g}.")


def main():
    multiplicities()
    print("Verified ordered multiplicities through total frequency 48.")
    for length in (0.018, 0.126, 0.7, 2.4, 3.0):
        lower = (1-(length/pi)**2)*720/length**3
        best = minimum(length)
        require(lower < best < min(cost(2, length), cost(3, length)), "cost ordering")
        qerr, serr = (fourier(a, length) for a in (2, 3))
        print(f"L={length:g} minimum={best:.10g} corrected quartic and raw sextic "
              f"relative residuals {qerr:.2g}, {serr:.2g}")
    table_check()
    print("Vacuum pulse checks passed.")


if __name__ == "__main__":
    main()
