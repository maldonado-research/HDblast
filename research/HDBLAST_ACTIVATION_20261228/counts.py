"""Conformal energy and particle counts of a free, real, squeezed scalar on S^3.

Python 3.10+ standard library. Run without flags to verify saved tables.
"""
import csv
from itertools import accumulate
from math import asin, asinh, sinh, exp, expm1, fsum, isclose, log, log1p, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
M = 512
L = 2500  # maximum pair energy, in units where one ground-state pair contributes 1


def coefficients(log_derivative, p0):
    """Extract positive coefficients from zP'(z) = A(z)P(z)."""
    p = [p0]
    for j in range(1, len(log_derivative)):
        p.append(fsum(map(float.__mul__, log_derivative[1:j+1], p[::-1])) / j)
    return p


def squeezed(levels):
    """Marginal laws of energy/2 and particle count/2."""
    q0 = exp(-fsum(n*n*log1p(x)/2 for n, x in levels))
    a, b = [0.] * (L+1), [0.] * (L+1)
    for n, x in levels:
        q = x / (1+x)
        power = n*n*q/2
        for h in range(1, L+1):
            if not power:
                break
            b[h] += power
            if n*h <= L:
                a[n*h] += n*power
            power *= q
    return coefficients(a, q0), coefficients(b, q0)


def joint(levels, upper=24):
    """Joint coefficients P(count=2k, energy=2j), exact rectangle through j=upper."""
    p = [[0.] * (upper+1) for _ in range(upper+1)]
    p[0][0] = exp(-fsum(n*n*log1p(x)/2 for n, x in levels))
    for k in range(1, upper+1):
        for j in range(k, upper+1):
            p[k][j] = fsum(
                n*n/2 * (x/(1+x))**h * p[k-h][j-n*h]
                for n, x in levels[:j] for h in range(1, min(k, j//n)+1)
            ) / k
    return p


def sectors():
    """Exact even-C degeneracy and mean C at E=0,2,...,2L; signed Euler transforms."""
    size = 2*L + 1
    D, W = [0] * size, [0] * size
    for s in (1, -1):
        A, B = [0] * size, [0] * size
        for n in range(1, M+1):
            for j in range(n, size, n):
                t = n*n*s**(j//n)
                A[j] += n*t
                B[j] += t
        d = [1]
        D[0] += 1
        for j in range(1, size):
            total = sum(map(int.__mul__, A[1:j+1], d[::-1]))
            c, rem = divmod(total, j)
            assert rem == 0
            if j % 2 == 0:
                D[j] += c
                W[j] += sum(map(int.__mul__, B[1:j+1], d[::-1]))
            d.append(c)
        if s == 1:
            even_E_only = d[::2]
    assert all(x > 0 and x % 2 == 0 for x in D[::2])
    assert all(0 <= w <= j*d and w % 4 == 0 for j, (d,w) in enumerate(zip(D,W)))
    return [x // 2 for x in D[::2]], [w/d for w,d in zip(W[::2], D[::2])], even_E_only


def gibbs(beta, project='both'):
    """Log partition and thermodynamic means at inverse conformal temperature beta."""
    pieces = []
    terms = {'both': [(1,1), (-1,1), (1,-1), (-1,-1)],
             'energy': [(1,1), (1,-1)], 'none': [(1,1)]}
    for s,t in terms[project]:
        log_z = c = e = 0.
        for n in range(1, M+1):
            y = s * (t if n % 2 else 1) * exp(-n*beta)
            log_z -= n*n*log1p(-y)
            x = n*n*y/(1-y)
            c += x
            e += n*x
        pieces.append((log_z,c,e))
    peak = max(p[0] for p in pieces)
    weights = [exp(z-peak) for z,c,e in pieces]
    norm = fsum(weights)
    return (peak + log(norm/len(weights)),
            *(fsum(w*p[i] for w,p in zip(weights,pieces))/norm for i in (1,2)))


def canonical(beta, D, project='both'):
    z = gibbs(beta,project)[0]
    return [exp(log(d) - beta*(2*j) - z) for j,d in enumerate(D)]


def root(fn):
    """Bisection for functions positive on the left of a root."""
    a,b = .18, 1.1
    assert fn(a) > 0 and fn(b) < 0
    for _ in range(45):
        m = (a+b)/2
        if fn(m)>0:
            a = m
        else:
            b = m
    return (a+b)/2


def uniform_gap(P, D, beta, project='both', panels=200):
    """Endpoint envelopes giving a TV lower bound against every projected Gibbs law."""
    # For any one energy G_beta(E) is log-concave in beta, hence
    # its minimum in a closed cell occurs at one endpoint.
    # In the two exterior regions use stochastic ordering of the CDF.
    left = canonical(0.8*beta,D,project)
    gap = max(p-g for p,g in zip(accumulate(P),accumulate(left)))
    for i in range(1,panels+1):
        right = canonical((0.8+0.4*i/panels)*beta,D,project)
        gap = min(gap, fsum(max(min(a,b)-p,0.) for a,b,p in zip(left,right,P)))
        left = right
    return min(gap,max(g-p for p,g in zip(accumulate(P),accumulate(left))))


def decisions(rows, laws, label):
    """One cut for A at r=1 versus B at each of three reduced thresholds."""
    F = [list(accumulate(p)) for p in laws]
    assert [x['source'] for x in rows] == ['B']*4 + ['A']*4
    assert [x['factor'] for x in rows[:4]] == [x['factor'] for x in rows[5:]+rows[4:5]]
    assert float(rows[4]['factor']) == 1.
    worst = [a-max(b,c,d) for a,b,c,d in zip(F[4],*F[:3])]
    j = worst.index(max(worst))
    A = 4
    checks = []
    for i in range(4):
        tv = lambda x,y: fsum(max(p-q,0.) for p,q in zip(laws[x],laws[y]))
        common = i+5 if i < 3 else 4
        checks.append(dict(measure=label,factor=rows[i]['factor'],cut=2*j,
                        A_reference_CDF=F[A][j],B_CDF=F[i][j],A_common_CDF=F[common][j],
                        accuracy=(1+F[A][j]-F[i][j])/2,
                        TV_vs_A_reference=tv(A,i),TV_vs_A_common=tv(common,i)))
    assert abs(min(x['TV_vs_A_reference'] for x in checks[:3])-worst[j]) < 1e-10
    return checks


def affinity(levels, reference):
    """Classical Bhattacharyya coefficient for all real oscillator counts."""
    L = fsum(n*n*log1p(2*sinh((asinh(sqrt(x))-asinh(sqrt(y)))/2)**2)
             for (n,x),(_,y) in zip(levels,reference,strict=True))
    return exp(-L/2), (1+sqrt(-expm1(-L)))/2


def quantile(P, x):
    return 2 * next(i for i,p in enumerate(accumulate(P)) if p >= x)


def compute(row, levels, D, avgC, De):
    e,c,r = map(float, (row['energy'],row['particles'],row['release']))
    assert [n for n,x in levels] == list(range(1,M+1))
    assert all(x >= 0 for n,x in levels)
    assert isclose(c,fsum(n*n*x for n,x in levels), rel_tol=2e-13)
    assert isclose(e,fsum(n**3*x for n,x in levels), rel_tol=2e-13)
    P,Q = squeezed(levels)
    J = joint(levels)
    for j, col in enumerate(zip(*J)):
        assert isclose(fsum(col), P[j], rel_tol=5e-13)
    varE = 2*fsum(n**4*x*(1+x) for n,x in levels)
    varC = 2*fsum(n**2*x*(1+x) for n,x in levels)
    covCE = 2*fsum(n**3*x*(1+x) for n,x in levels)
    tail = e - fsum(2*j*p for j,p in enumerate(P))
    # Chernoff at s=.01. C <= E event by event.
    cap = exp(-.01*(2*L) - fsum(n*n/2*log1p(-x*expm1(.02*n)) for n,x in levels))
    assert cap < 1e-11
    assert abs(tail) < 1e-7
    for dist,mean,var in ((P,e,varE),(Q,c,varC)):
        assert abs(1-fsum(dist)) < 1e-10
        assert abs(mean-fsum(2*j*p for j,p in enumerate(dist))) < 1e-7
        assert isclose(var, fsum((2*j-mean)**2*p for j,p in enumerate(dist)),rel_tol=1e-7)
    beta0 = root(lambda b: gibbs(b, 'none')[2]-e)
    c0 = gibbs(beta0,'none')[1]
    beta = root(lambda b: gibbs(b)[2]-e)
    c_proj = gibbs(beta)[1]
    g = canonical(beta,D)
    assert abs(1-fsum(g)) < 1e-10
    assert isclose(c_proj,fsum(y*z for y,z in zip(g,avgC)),rel_tol=1e-10)
    assert isclose(e,fsum(2*j*p for j,p in enumerate(g)),rel_tol=1e-10)
    tv = fsum(max(x-y,0.) for x,y in zip(P,g))
    gap = uniform_gap(P,D,beta)
    gap_energy = uniform_gap(P,De,beta,'energy')
    assert 0 < gap < tv and gap_energy > 0
    window = float(row['tau4']) - float(row['tau_release'])
    assert window > 0
    integrated = asin(min(gap,gap_energy))
    c_shell = fsum(x*z for x,z in zip(P,avgC))

    def rate(c_target):
        return log(c_target/c)/(2*log(4/r))

    return P,Q,dict(source=row['source'],factor=row['factor'],P_empty=P[0],P_one_pair=Q[1],
                C05=quantile(Q,.05),C50=quantile(Q,.5),C95=quantile(Q,.95),
                E05=quantile(P,.05),E50=quantile(P,.5),E95=quantile(P,.95),
                P_E_gt_twice_mean=1-fsum(P[:int(e)+1]),corr_CE=covCE/sqrt(varC*varE),
                beta_Planck=beta0,C_Planck=c0,beta_projected=beta,C_projected=c_proj,
                TV_at_matched_mean=tv,
                Chernoff_E_gt_5000=cap,TV_lower_all_beta=gap,TV_lower_E_even=gap_energy,C_uniform_sectors=c_shell,
                rate_Planck=rate(c0),rate_uniform_sectors=rate(c_shell),
                min_mix_integral=integrated,min_mean_mix_spread=integrated/window)


def main():
    with (ROOT/'release_windows.csv').open() as f:
        rows = list(csv.DictReader(f))
    with (ROOT/'outgoing.csv').open() as f:
        spectra = list(csv.DictReader(f))
    assert len(rows) == 8 and len(spectra) == M*len(rows)
    D,avgC,De = sectors()
    results, energies, particles, modes = [], [], [], []
    for row in rows:
        levels = [(int(s['n']),float(s['occupation'])) for s in spectra
                  if (s['source'],s['factor']) == (row['source'],row['factor'])]
        P,Q,result = compute(row, levels, D, avgC, De)
        modes.append(levels)
        energies.append(P)
        particles.append(Q)
        print(row['source'],row['factor'], 'TV lower bound',result['TV_lower_all_beta'])
        results.append(result)
    save('counts.csv',results)
    tests = decisions(rows,energies,'E') + decisions(rows,particles,'C')
    save('decisions.csv',tests)
    bounds = []
    for i in range(4):
        common = i+5 if i < 3 else 4
        a,b = affinity(modes[i],modes[4])
        c,d = affinity(modes[i],modes[common])
        for t in (tests[i],tests[i+4]):
            assert (1+t['TV_vs_A_reference'])/2 <= b and (1+t['TV_vs_A_common'])/2 <= d
        bounds.append(dict(factor=rows[i]['factor'],affinity_A_reference=a,
                           accuracy_upper_A_reference=b,affinity_A_common=c,
                           accuracy_upper_A_common=d))
    save('affinity.csv',bounds)


def save(name,results):
    path = ROOT/name
    if '--write' in sys.argv:
        with path.open('w',newline='') as f:
            w = csv.DictWriter(f,results[0],lineterminator='\n')
            w.writeheader()
            w.writerows(results)
    with path.open() as f:
        for new,old in zip(results,csv.DictReader(f),strict=True):
            for key,x in new.items():
                if isinstance(x,str):
                    assert x == old[key]
                else:
                    assert isclose(x,float(old[key]),rel_tol=2e-11,abs_tol=1e-14),(key,x,old[key])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Verification requires Python assertions')
    main()
